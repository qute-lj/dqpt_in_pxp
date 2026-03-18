include(joinpath(@__DIR__, "..", "src", "PXPDQPT.jl"))

using MPSKit: truncrank
using .PXPDQPT

function parse_cli(args::Vector{String})
    cfg = (
        dt = 0.05,
        steps = 120,
        target_bond_dim = 16,
        expansion_rank = nothing,
        expansion_steps = nothing,
        auto_reach_fraction = 0.85,
        unit_cell = 2,
        initial_perturbation = 1.0e-10,
        perturbation_seed = 1234,
        output_prefix = "pxp_imps_dqpt",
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
        elseif key == "--output-prefix"
            cfg = (; cfg..., output_prefix = value)
        else
            throw(ArgumentError("unknown argument: $key"))
        end

        i += 2
    end

    return cfg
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
    )

    tsv_path = joinpath(outdir, cfg.output_prefix * ".tsv")
    svg_path = joinpath(outdir, cfg.output_prefix * ".svg")

    PXPDQPT.save_result_tsv(result, tsv_path)
    PXPDQPT.save_result_svg(result, svg_path)

    println("tsv: " * tsv_path)
    println("svg: " * svg_path)
    println("final rate: " * string(last(result.rate)))
    println("expansion rank: " * string(expansion.expansion_rank))
    println("expansion steps: " * string(expansion.expansion_steps))
    println("max bond dim: " * string(maximum(result.bond_dim)))
    println("final correlation length: " * string(last(result.correlation_length)))
end

main(ARGS)
