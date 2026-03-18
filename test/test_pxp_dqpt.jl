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
        @test isdefined(PXPDQPT, :pxp_infinite_hamiltonian)
        @test isdefined(PXPDQPT, :pxp_imps_transfer_eigs)
        @test isdefined(PXPDQPT, :pxp_imps_transfer_init)
        @test isdefined(PXPDQPT, :suggest_pxp_imps_expansion)
        @test isdefined(PXPDQPT, :z2_product_state)
        @test isdefined(PXPDQPT, :z2_infinite_product_state)
        @test isdefined(PXPDQPT, :loschmidt_rate)
        @test isdefined(PXPDQPT, :loschmidt_density)
        @test isdefined(PXPDQPT, :run_pxp_quench)
        @test isdefined(PXPDQPT, :run_pxp_imps_quench)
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

    @testset "PXPDQPT infinite behaviors" begin
        schedule_128 = PXPDQPT.suggest_pxp_imps_expansion(; target_bond_dim = 128, steps = 100)
        @test schedule_128.expansion_rank == 2
        @test schedule_128.expansion_steps == 64

        schedule_256 = PXPDQPT.suggest_pxp_imps_expansion(; target_bond_dim = 256, steps = 100)
        @test schedule_256.expansion_rank == 3
        @test schedule_256.expansion_steps == 85

        H = PXPDQPT.pxp_infinite_hamiltonian()
        @test length(H) == 2

        psi0 = PXPDQPT.z2_infinite_product_state()
        @test length(psi0) == 2
        @test PXPDQPT.loschmidt_density(0.5 + 0.0im) ≈ -log(0.25)
        @test isinf(PXPDQPT.loschmidt_density(0.0 + 0.0im))

        result = PXPDQPT.run_pxp_imps_quench(;
            dt = 0.05,
            steps = 1,
            target_bond_dim = 1,
            expansion_steps = 0,
            unit_cell = 2,
        )
        @test length(result.times) == 2
        @test result.correlation_length[1] == 0.0

        grown = PXPDQPT.run_pxp_imps_quench(;
            dt = 0.05,
            steps = 2,
            target_bond_dim = 2,
            expansion_steps = 1,
            unit_cell = 2,
            expansion_trscheme = truncrank(1),
            initial_perturbation = 1.0e-10,
            perturbation_seed = 7,
            return_state = true,
        )
        @test maximum(grown.bond_dim) >= 2
        @test grown.rate[1] == 0.0

        spectrum = PXPDQPT.pxp_imps_transfer_eigs(grown.final_state; num_vals = 2, tol = 1.0e-8)
        @test length(spectrum.eigenvalues) == 2
        @test spectrum.converged >= 1
        @test all(isfinite, abs.(spectrum.eigenvalues))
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
