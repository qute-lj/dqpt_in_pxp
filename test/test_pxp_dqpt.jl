using Test

const SRC_PATH = normpath(joinpath(@__DIR__, "..", "src", "PXPDQPT.jl"))

@testset "PXPDQPT scaffold" begin
    @test isfile(SRC_PATH)
end

if isfile(SRC_PATH)
    include(SRC_PATH)
    using .PXPDQPT
    using MPSKit
    using TensorKit

    @testset "PXPDQPT API scaffold" begin
        @test isdefined(Main, :PXPDQPT)
        @test isdefined(PXPDQPT, :pxp_hamiltonian)
        @test isdefined(PXPDQPT, :z2_product_state)
        @test isdefined(PXPDQPT, :loschmidt_rate)
        @test isdefined(PXPDQPT, :run_pxp_quench)
        @test isdefined(PXPDQPT, :save_result_tsv)
        @test isdefined(PXPDQPT, :save_result_svg)
    end

    @testset "PXPDQPT finite behaviors" begin
        L = 6
        H = PXPDQPT.pxp_hamiltonian(L)
        @test length(H) == L

        psi0 = PXPDQPT.z2_product_state(L)
        @test length(psi0) == L
        @test PXPDQPT.loschmidt_rate(0.5 + 0.0im, 4) ≈ -log(0.25) / 4
        @test isinf(PXPDQPT.loschmidt_rate(0.0 + 0.0im, 4))

        result = PXPDQPT.run_pxp_quench(; L = L, dt = 0.05, steps = 2, chi = 4)
        @test length(result.times) == 3
        @test result.times[1] == 0.0
        @test length(result.rate) == length(result.times)
        @test all(isfinite, result.rate)
    end

    @testset "PXPDQPT output helpers" begin
        result = (
            times = [0.0, 0.1, 0.2],
            rate = [0.0, 0.1, 0.2],
            entropy_mid = [0.0, 0.0, 0.0],
            bond_dim_mid = [1, 2, 2],
            energy = [0.0, 0.0, 0.0],
        )
        mktempdir() do dir
            tsv_path = joinpath(dir, "smoke.tsv")
            svg_path = joinpath(dir, "smoke.svg")
            PXPDQPT.save_result_tsv(result, tsv_path)
            PXPDQPT.save_result_svg(result, svg_path)
            @test isfile(tsv_path)
            @test isfile(svg_path)
        end
    end
end
