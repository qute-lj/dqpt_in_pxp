module PXPDQPT

using DelimitedFiles
using MPSKit
using TensorKit

export loschmidt_rate
export pxp_hamiltonian
export run_pxp_quench
export save_result_svg
export save_result_tsv
export z2_product_state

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

function loschmidt_rate(overlap::Number, L::Integer; floor::Float64 = 1e-30)
    return -log(max(abs2(overlap), floor)) / L
end

function _mid_entropy(psi)
    site = max(1, min(length(psi) - 1, cld(length(psi), 2)))
    return real(entropy(psi, site))
end

function _mid_bond_dim(psi)
    site = max(1, min(length(psi) - 1, cld(length(psi), 2)))
    return dim(right_virtualspace(psi, site))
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

function save_result_tsv(result, path::AbstractString)
    open(path, "w") do io
        println(io, join(["time", "rate", "entropy_mid", "bond_dim_mid", "energy"], '\t'))
        for i in eachindex(result.times)
            println(
                io,
                join(
                    (
                        result.times[i],
                        result.rate[i],
                        result.entropy_mid[i],
                        result.bond_dim_mid[i],
                        result.energy[i],
                    ),
                    '\t',
                ),
            )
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
    xmin = minimum(result.times)
    xmax = maximum(result.times)
    ymin = minimum(result.rate)
    ymax = maximum(result.rate)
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
            ) for (t, r) in zip(result.times, result.rate)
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
