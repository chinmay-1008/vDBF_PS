using vDBF_PS
using Test
using PauliStrings
using Printf
using LinearAlgebra
using Random

"""
    test_opt_diag_dbf.jl

    Test the optimized DBF diagonalization routine on a sample Hamiltonian.
"""

@testset "test_opt_diag_dbf" begin
    N = 4
    Random.seed!(12)
    H = vDBF_PS.af_heisenberg(N, 1, 2, 3, z=.1)
    # H = rand_operator(N, n_paulis=50)
    H = (H + H')*0.5
    cutoff(H, 1e-10)
    
    evals1 = eigvals(Matrix(H))
    evals2 = eigvals(Matrix(psdiag(H)))
    @printf(" ||H||  = %12.8f\n", psnorm(H))
    @printf(" ||Hd|| = %12.8f\n", psnorm(psdiag(H)))
    @printf(" ||Ho|| = %12.8f\n", psnorm(H - psdiag(H)))

    H, gi, θi = dbf_diag(H, max_iter=2000, conv_thresh=1e-7, evolve_coeff_thresh=1e-8)

    evals3 = eigvals(Matrix(H))
    evals4 = eigvals(Matrix(psdiag(H)))
    @printf(" %3s %12s %12s %12s %12s\n", "Idx", "H", "diag(H)", "U'HU", "diag(U'HU)")
    for i in 1:2^N
        @printf(" %3i %12.8f %12.8f %12.8f %12.8f\n", i, evals1[i], evals2[i], evals3[i], evals4[i])
        @test isapprox(evals1[i], evals3[i], atol=1e-3)
        @test isapprox(evals3[i], evals4[i], atol=1e-3)
    end

end
