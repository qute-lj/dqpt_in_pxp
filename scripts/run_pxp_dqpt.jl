include(joinpath(@__DIR__, "..", "src", "PXPDQPT.jl"))

using .PXPDQPT

function parse_cli(args::Vector{String})
    cfg = (
        L = 16,
        dt = 0.05,
        steps = 120,
        chi = 32,
        output_prefix = "pxp_dqpt",
    )

    i = 1
    while i <= length(args)
        key = args[i]
        i == length(args) && throw(ArgumentError("missing value for $key"))
        value = args[i + 1]

        if key == "--L"
            cfg = (; cfg..., L = parse(Int, value))
        elseif key == "--dt"
            cfg = (; cfg..., dt = parse(Float64, value))
        elseif key == "--steps"
            cfg = (; cfg..., steps = parse(Int, value))
        elseif key == "--chi"
            cfg = (; cfg..., chi = parse(Int, value))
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

    result = PXPDQPT.run_pxp_quench(; L = cfg.L, dt = cfg.dt, steps = cfg.steps, chi = cfg.chi)

    tsv_path = joinpath(outdir, cfg.output_prefix * ".tsv")
    svg_path = joinpath(outdir, cfg.output_prefix * ".svg")

    PXPDQPT.save_result_tsv(result, tsv_path)
    PXPDQPT.save_result_svg(result, svg_path)

    println("tsv: " * tsv_path)
    println("svg: " * svg_path)
    println("final rate: " * string(last(result.rate)))
    println("max bond dim: " * string(maximum(result.bond_dim_mid)))
end

main(ARGS)
