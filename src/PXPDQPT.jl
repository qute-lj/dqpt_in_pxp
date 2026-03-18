module PXPDQPT

using DelimitedFiles
using KrylovKit: eigsolve
using MPSKit
using Random
using TensorKit

export loschmidt_rate
export loschmidt_density
export pxp_hamiltonian
export pxp_infinite_hamiltonian
export pxp_imps_transfer_eigs
export pxp_imps_transfer_init
export pxp_imps_transfer_matrix
export pxp_imps_transfer_spectrum
export pxp_imps_transfer_summary
export suggest_pxp_imps_expansion
export run_pxp_quench
export run_pxp_imps_quench
export save_result_svg
export save_result_tsv
export z2_product_state
export z2_infinite_product_state

const SPIN_HALF_SPACE = ℂ^2
const RANK_ONE_SPACE = ℂ^1

function _local_operator(matrix::AbstractMatrix{<:Number})
    return TensorMap(ComplexF64.(matrix), SPIN_HALF_SPACE, SPIN_HALF_SPACE)
end

const SIGMA_X = _local_operator([0 1; 1 0])
const PROJECTOR_ZERO = _local_operator([1 0; 0 0])

function _product_tensor(amplitudes::AbstractVector{<:Number})
    data = reshape(ComplexF64.(collect(amplitudes)), 1, 2, 1)
    return TensorMap(data, RANK_ONE_SPACE ⊗ SPIN_HALF_SPACE ← RANK_ONE_SPACE)
end

function _normalized_amplitudes(amplitudes::AbstractVector{<:Number})
    values = ComplexF64.(collect(amplitudes))
    norm_value = sqrt(sum(abs2, values))
    iszero(norm_value) && throw(ArgumentError("state amplitudes cannot all be zero"))
    return values ./ norm_value
end

function pxp_hamiltonian(L::Integer)
    L >= 3 || throw(ArgumentError("PXP finite chain requires L >= 3"))
    lattice = fill(SPIN_HALF_SPACE, L)
    return FiniteMPOHamiltonian(
        lattice,
        (i - 1, i, i + 1) => PROJECTOR_ZERO ⊗ SIGMA_X ⊗ PROJECTOR_ZERO for i in 2:(L - 1)
    )
end

function z2_product_state(L::Integer)
    L >= 1 || throw(ArgumentError("state length must be positive"))
    zero_state = ComplexF64[1.0, 0.0]
    one_state = ComplexF64[0.0, 1.0]
    data = [
        _product_tensor(isodd(i) ? one_state : zero_state) for i in 1:L
    ]
    return FiniteMPS(data)
end

function pxp_infinite_hamiltonian(unit_cell::Integer = 2)
    unit_cell >= 1 || throw(ArgumentError("unit cell must be positive"))
    local_term = PROJECTOR_ZERO ⊗ SIGMA_X ⊗ PROJECTOR_ZERO
    H = InfiniteMPOHamiltonian(local_term)
    return unit_cell == 1 ? H : repeat(H, unit_cell)
end

function z2_infinite_product_state(unit_cell::Integer = 2)
    unit_cell >= 1 || throw(ArgumentError("unit cell must be positive"))
    zero_state = ComplexF64[1.0, 0.0]
    one_state = ComplexF64[0.0, 1.0]
    data = [
        _product_tensor(isodd(i) ? one_state : zero_state) for i in 1:unit_cell
    ]
    return InfiniteMPS(data)
end

function _perturbed_z2_infinite_product_state(
    unit_cell::Integer;
    perturbation::Real,
    seed::Integer,
)
    perturbation >= 0 || throw(ArgumentError("perturbation must be non-negative"))
    perturbation == 0 && return z2_infinite_product_state(unit_cell)

    rng = MersenneTwister(seed)
    zero_state = ComplexF64[1.0, 0.0]
    one_state = ComplexF64[0.0, 1.0]
    data = map(1:unit_cell) do i
        base = isodd(i) ? one_state : zero_state
        noise = ComplexF64[
            randn(rng) + im * randn(rng),
            randn(rng) + im * randn(rng),
        ]
        _product_tensor(_normalized_amplitudes(base .+ perturbation .* noise))
    end
    return InfiniteMPS(data)
end

function loschmidt_rate(overlap::Number, L::Integer)
    return -log(abs2(overlap)) / L
end

function loschmidt_density(overlap::Number, unit_cell::Integer = 1)
    unit_cell >= 1 || throw(ArgumentError("unit cell must be positive"))
    return -log(abs2(overlap)) / unit_cell
end

function _mid_entropy(psi)
    site = max(1, min(length(psi) - 1, cld(length(psi), 2)))
    return real(entropy(psi, site))
end

function _mid_bond_dim(psi)
    site = max(1, min(length(psi) - 1, cld(length(psi), 2)))
    return dim(right_virtualspace(psi, site))
end

function _max_bond_dim(psi)
    return maximum(dim(right_virtualspace(psi, site)) for site in 1:length(psi))
end

function _correlation_length_value(psi)
    try
        values = correlation_length(psi)
        return real(values isa Number ? values : first(values))
    catch err
        if err isa BoundsError
            # Rank-1 product states have no subleading transfer eigenvalue, so ξ = 0.
            return 0.0
        end
        rethrow()
    end
end

function _correlation_length_from_spectrum(values)
    finite_values = [value for value in values if abs(value) < 1 - 1.0e-12]
    isempty(finite_values) && return 0.0
    return real(correlation_length(collect(values)))
end

function pxp_imps_transfer_matrix(above::InfiniteMPS; below::InfiniteMPS = above)
    return MPSKit.TransferMatrix(above.AL, below.AL)
end

function pxp_imps_transfer_init(
    above::InfiniteMPS;
    below::InfiniteMPS = above,
    sector = first(sectors(oneunit(left_virtualspace(above, 1)))),
)
    return MPSKit.randomize!(
        similar(
            above.AL[1],
            left_virtualspace(below, 1),
            ℂ[typeof(sector)](sector => 1)' * left_virtualspace(above, 1),
        ),
    )
end

function pxp_imps_transfer_eigs(
    above::InfiniteMPS;
    below::InfiniteMPS = above,
    num_vals::Integer = 6,
    tol = 1.0e-10,
    sector = first(sectors(oneunit(left_virtualspace(above, 1)))),
    krylovdim::Integer = max(20, 2 * num_vals),
)
    num_vals >= 1 || throw(ArgumentError("num_vals must be positive"))
    krylovdim >= num_vals || throw(ArgumentError("krylovdim must be at least num_vals"))

    init = pxp_imps_transfer_init(above; below = below, sector = sector)
    transferspace = fuse(left_virtualspace(above, 1) * left_virtualspace(below, 1)')
    requested = min(dim(transferspace, sector), num_vals)
    requested >= 1 || throw(ArgumentError("requested transfer sector has zero dimension"))

    values, vectors, info = eigsolve(
        flip(pxp_imps_transfer_matrix(above; below = below)),
        init,
        requested,
        :LM;
        tol = tol,
        krylovdim = krylovdim,
    )
    order = sortperm(abs.(values); rev = true)

    return (
        eigenvalues = collect(values[order]),
        eigenvectors = collect(vectors[order]),
        converged = info.converged,
        residuals = collect(info.normres),
        requested = requested,
        sector = sector,
        krylovdim = krylovdim,
    )
end

function pxp_imps_transfer_spectrum(
    psi::InfiniteMPS;
    num_vals::Integer = 6,
    tol = 1.0e-10,
    kwargs...,
)
    spectrum = pxp_imps_transfer_eigs(psi; num_vals = num_vals, tol = tol, kwargs...)
    return spectrum.eigenvalues
end

function pxp_imps_transfer_summary(
    psi::InfiniteMPS;
    num_vals::Integer = 6,
    tol = 1.0e-10,
    kwargs...,
)
    spectrum = pxp_imps_transfer_eigs(psi; num_vals = num_vals, tol = tol, kwargs...)
    values = spectrum.eigenvalues
    return (
        eigenvalues = values,
        magnitudes = abs.(values),
        phases = angle.(values),
        correlation_length = _correlation_length_from_spectrum(values),
        converged = spectrum.converged,
        residuals = spectrum.residuals,
        requested = spectrum.requested,
        sector = spectrum.sector,
        krylovdim = spectrum.krylovdim,
        unit_cell = length(psi),
    )
end

function suggest_pxp_imps_expansion(;
    target_bond_dim::Integer,
    steps::Integer,
    reach_fraction::Real = 0.85,
)
    target_bond_dim >= 1 || throw(ArgumentError("target bond dimension must be positive"))
    steps >= 1 || throw(ArgumentError("steps must be positive"))
    0 < reach_fraction <= 1 ||
        throw(ArgumentError("reach_fraction must lie in the interval (0, 1]"))

    if target_bond_dim == 1
        return (
            expansion_rank = 1,
            expansion_steps = 0,
            expansion_trscheme = truncrank(1),
            reach_fraction = Float64(reach_fraction),
        )
    end

    target_reach_step = clamp(round(Int, steps * reach_fraction), 1, steps)
    expansion_rank = max(1, cld(target_bond_dim - 1, target_reach_step))
    expansion_steps = min(steps, cld(target_bond_dim - 1, expansion_rank))

    return (
        expansion_rank = expansion_rank,
        expansion_steps = expansion_steps,
        expansion_trscheme = truncrank(expansion_rank),
        reach_fraction = Float64(reach_fraction),
    )
end

function run_pxp_quench(;
    L::Integer = 10,
    dt::Real = 0.05,
    steps::Integer = 40,
    chi::Integer = 16,
)
    steps >= 1 || throw(ArgumentError("steps must be positive"))
    chi >= 1 || throw(ArgumentError("chi must be positive"))

    H = pxp_hamiltonian(L)
    psi0 = z2_product_state(L)
    psi = deepcopy(psi0)
    envs = environments(psi, H)
    alg = TDVP2(; trscheme = truncrank(chi))

    times = collect(0.0:Float64(dt):(Float64(dt) * steps))
    rate = Vector{Float64}(undef, length(times))
    entropy_mid = Vector{Float64}(undef, length(times))
    bond_dim_mid = Vector{Int}(undef, length(times))
    energy = Vector{Float64}(undef, length(times))

    for (k, t) in enumerate(times)
        overlap = dot(psi0, psi)
        rate[k] = loschmidt_rate(overlap, L)
        entropy_mid[k] = _mid_entropy(psi)
        bond_dim_mid[k] = _mid_bond_dim(psi)
        energy[k] = real(expectation_value(psi, H, envs))

        if k < length(times)
            psi, envs = timestep(psi, H, t, dt, alg, envs)
        end
    end

    return (
        times = times,
        rate = rate,
        entropy_mid = entropy_mid,
        bond_dim_mid = bond_dim_mid,
        energy = energy,
    )
end

function run_pxp_imps_quench(;
    dt::Real = 0.05,
    steps::Integer = 40,
    target_bond_dim::Integer = 16,
    expansion_steps::Integer = min(steps, max(target_bond_dim - 1, 0)),
    expansion_trscheme = truncrank(1),
    unit_cell::Integer = 2,
    initial_perturbation::Real = 1.0e-10,
    perturbation_seed::Integer = 1234,
    return_state::Bool = false,
)
    steps >= 1 || throw(ArgumentError("steps must be positive"))
    target_bond_dim >= 1 || throw(ArgumentError("target bond dimension must be positive"))
    expansion_steps >= 0 || throw(ArgumentError("expansion_steps must be non-negative"))
    initial_perturbation >= 0 ||
        throw(ArgumentError("initial perturbation must be non-negative"))

    H = pxp_infinite_hamiltonian(unit_cell)
    psi0 = z2_infinite_product_state(unit_cell)
    psi = copy(psi0)
    envs = environments(psi, H)
    seeded_growth = false

    times = collect(0.0:Float64(dt):(Float64(dt) * steps))
    rate = Vector{Float64}(undef, length(times))
    bond_dim = Vector{Int}(undef, length(times))
    correlation_len = Vector{Float64}(undef, length(times))
    energy = Vector{Float64}(undef, length(times))

    for (k, t) in enumerate(times)
        overlap = dot(psi0, psi)
        rate[k] = loschmidt_density(overlap, length(psi0))
        bond_dim[k] = _max_bond_dim(psi)
        correlation_len[k] = _correlation_length_value(psi)
        energy[k] = real(expectation_value(psi, H, envs))

        if k < length(times)
            if k <= expansion_steps && bond_dim[k] < target_bond_dim
                if !seeded_growth && bond_dim[k] == 1 && initial_perturbation > 0
                    psi = _perturbed_z2_infinite_product_state(
                        unit_cell;
                        perturbation = initial_perturbation,
                        seed = perturbation_seed,
                    )
                    envs = environments(psi, H)
                    seeded_growth = true
                end
                remaining_rank = target_bond_dim - bond_dim[k]
                step_trscheme = expansion_trscheme & truncrank(remaining_rank)
                psi, envs = changebonds(
                    psi,
                    H,
                    OptimalExpand(; trscheme = step_trscheme),
                    envs,
                )
            end
            psi, envs = timestep(psi, H, t, dt, TDVP(), envs)
        end
    end

    result = (
        times = times,
        rate = rate,
        bond_dim = bond_dim,
        correlation_length = correlation_len,
        energy = energy,
    )
    if return_state
        return (; result..., final_state = psi, initial_state = psi0, hamiltonian = H)
    end
    return result
end

function save_result_tsv(result, path::AbstractString)
    fields = collect(propertynames(result))
    isempty(fields) && throw(ArgumentError("result must provide at least one column"))
    headers = map(fields) do field
        return field === :times ? "time" : String(field)
    end
    nrows = length(getproperty(result, first(fields)))

    open(path, "w") do io
        println(io, join(headers, '\t'))
        for i in 1:nrows
            row = map(field -> getproperty(result, field)[i], fields)
            println(io, join(row, '\t'))
        end
    end
    return path
end

function _svg_x(value, xmin, xmax, width, left_pad, right_pad)
    span = xmax == xmin ? 1.0 : (xmax - xmin)
    return left_pad + (value - xmin) * (width - left_pad - right_pad) / span
end

function _svg_y(value, ymin, ymax, height, top_pad, bottom_pad)
    span = ymax == ymin ? 1.0 : (ymax - ymin)
    return height - bottom_pad - (value - ymin) * (height - top_pad - bottom_pad) / span
end

function save_result_svg(result, path::AbstractString; width::Int = 900, height::Int = 540)
    finite_points = [
        (t, r) for (t, r) in zip(result.times, result.rate) if isfinite(t) && isfinite(r)
    ]
    isempty(finite_points) &&
        throw(ArgumentError("result must contain at least one finite (time, rate) point"))

    xs = first.(finite_points)
    ys = last.(finite_points)
    xmin = minimum(xs)
    xmax = maximum(xs)
    ymin = minimum(ys)
    ymax = maximum(ys)
    if ymin == ymax
        ymin -= 1.0
        ymax += 1.0
    end

    left_pad = 70
    right_pad = 30
    top_pad = 40
    bottom_pad = 60

    points = join(
        [
            string(
                round(_svg_x(t, xmin, xmax, width, left_pad, right_pad); digits = 3),
                ",",
                round(_svg_y(r, ymin, ymax, height, top_pad, bottom_pad); digits = 3),
            ) for (t, r) in finite_points
        ],
        " ",
    )

    x_axis_y = height - bottom_pad
    y_axis_x = left_pad
    y_zero = ymin <= 0.0 <= ymax ? _svg_y(0.0, ymin, ymax, height, top_pad, bottom_pad) : nothing

    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(
            io,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">",
        )
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"$(width ÷ 2)\" y=\"24\" text-anchor=\"middle\" font-size=\"20\">PXP DQPT Return Rate</text>")
        println(io, "<line x1=\"$left_pad\" y1=\"$x_axis_y\" x2=\"$(width - right_pad)\" y2=\"$x_axis_y\" stroke=\"black\" stroke-width=\"2\"/>")
        println(io, "<line x1=\"$y_axis_x\" y1=\"$top_pad\" x2=\"$y_axis_x\" y2=\"$x_axis_y\" stroke=\"black\" stroke-width=\"2\"/>")
        if y_zero !== nothing
            println(io, "<line x1=\"$left_pad\" y1=\"$y_zero\" x2=\"$(width - right_pad)\" y2=\"$y_zero\" stroke=\"#cccccc\" stroke-width=\"1\" stroke-dasharray=\"6 6\"/>")
        end
        println(io, "<polyline fill=\"none\" stroke=\"#0b57d0\" stroke-width=\"3\" points=\"$points\"/>")
        println(io, "<text x=\"$(width ÷ 2)\" y=\"$(height - 18)\" text-anchor=\"middle\" font-size=\"16\">time</text>")
        println(io, "<text x=\"22\" y=\"$(height ÷ 2)\" text-anchor=\"middle\" font-size=\"16\" transform=\"rotate(-90 22 $(height ÷ 2))\">rate</text>")
        println(io, "<text x=\"$left_pad\" y=\"$(height - 36)\" font-size=\"13\">0.0</text>")
        println(io, "<text x=\"$(width - right_pad)\" y=\"$(height - 36)\" text-anchor=\"end\" font-size=\"13\">$(round(xmax; digits = 3))</text>")
        println(io, "<text x=\"$(left_pad - 10)\" y=\"$(top_pad + 4)\" text-anchor=\"end\" font-size=\"13\">$(round(ymax; digits = 4))</text>")
        println(io, "<text x=\"$(left_pad - 10)\" y=\"$x_axis_y\" text-anchor=\"end\" font-size=\"13\">$(round(ymin; digits = 4))</text>")
        println(io, "</svg>")
    end
    return path
end

end
