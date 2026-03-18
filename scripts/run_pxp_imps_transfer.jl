include(joinpath(@__DIR__, "..", "src", "PXPDQPT.jl"))

using MPSKit: truncrank
using .PXPDQPT

function parse_cli(args::Vector{String})
    cfg = (
        dt = 0.05,
        steps = 100,
        target_bond_dim = 8,
        expansion_rank = nothing,
        expansion_steps = nothing,
        auto_reach_fraction = 0.85,
        unit_cell = 2,
        initial_perturbation = 1.0e-10,
        perturbation_seed = 1234,
        num_vals = 6,
        output_prefix = "pxp_imps_transfer",
    )

    i = 1
    while i <= length(args)
        key = args[i]
        i == length(args) && throw(ArgumentError("missing value for $key"))
        value = args[i + 1]

        if key == "--dt"
            cfg = (; cfg..., dt = parse(Float64, value))
        elseif key == "--steps"
            cfg = (; cfg..., steps = parse(Int, value))
        elseif key == "--target-bond-dim"
            cfg = (; cfg..., target_bond_dim = parse(Int, value))
        elseif key == "--expansion-rank"
            cfg = (; cfg..., expansion_rank = parse(Int, value))
        elseif key == "--expansion-steps"
            cfg = (; cfg..., expansion_steps = parse(Int, value))
        elseif key == "--auto-reach-fraction"
            cfg = (; cfg..., auto_reach_fraction = parse(Float64, value))
        elseif key == "--unit-cell"
            cfg = (; cfg..., unit_cell = parse(Int, value))
        elseif key == "--initial-perturbation"
            cfg = (; cfg..., initial_perturbation = parse(Float64, value))
        elseif key == "--perturbation-seed"
            cfg = (; cfg..., perturbation_seed = parse(Int, value))
        elseif key == "--num-vals"
            cfg = (; cfg..., num_vals = parse(Int, value))
        elseif key == "--output-prefix"
            cfg = (; cfg..., output_prefix = value)
        else
            throw(ArgumentError("unknown argument: $key"))
        end

        i += 2
    end

    return cfg
end

function save_transfer_tsv(summary, path::AbstractString)
    open(path, "w") do io
        println(io, "index\treal\timag\tabs\tphase")
        for (idx, value) in enumerate(summary.eigenvalues)
            println(
                io,
                join((idx, real(value), imag(value), summary.magnitudes[idx], summary.phases[idx]), '\t'),
            )
        end
    end
    return path
end

function main(args::Vector{String})
    cfg = parse_cli(args)
    outdir = joinpath(@__DIR__, "..", "outputs")
    mkpath(outdir)
    expansion = if isnothing(cfg.expansion_rank) || isnothing(cfg.expansion_steps)
        PXPDQPT.suggest_pxp_imps_expansion(;
            target_bond_dim = cfg.target_bond_dim,
            steps = cfg.steps,
            reach_fraction = cfg.auto_reach_fraction,
        )
    else
        (
            expansion_rank = cfg.expansion_rank,
            expansion_steps = cfg.expansion_steps,
            expansion_trscheme = truncrank(cfg.expansion_rank),
            reach_fraction = cfg.auto_reach_fraction,
        )
    end

    result = PXPDQPT.run_pxp_imps_quench(;
        dt = cfg.dt,
        steps = cfg.steps,
        target_bond_dim = cfg.target_bond_dim,
        expansion_steps = expansion.expansion_steps,
        expansion_trscheme = expansion.expansion_trscheme,
        unit_cell = cfg.unit_cell,
        initial_perturbation = cfg.initial_perturbation,
        perturbation_seed = cfg.perturbation_seed,
        return_state = true,
    )
    summary = PXPDQPT.pxp_imps_transfer_summary(result.final_state; num_vals = cfg.num_vals)

    tsv_path = joinpath(outdir, cfg.output_prefix * ".tsv")
    save_transfer_tsv(summary, tsv_path)

    println("tsv: " * tsv_path)
    println("unit cell: " * string(summary.unit_cell))
    println("correlation length: " * string(summary.correlation_length))
    println("expansion rank: " * string(expansion.expansion_rank))
    println("expansion steps: " * string(expansion.expansion_steps))
    println("converged eigenvalues: " * string(summary.converged) * "/" * string(summary.requested))
    println("residuals: " * string(summary.residuals))
    println("dominant eigenvalues: " * string(summary.eigenvalues))
end

main(ARGS)
