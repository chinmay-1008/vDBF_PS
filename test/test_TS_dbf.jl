using vDBF_PS
using Test
using PauliStrings
using Printf
using LinearAlgebra
using Random
# @testset "test_diag_dbf" begin
function run()
    
    N = 4
    Random.seed!(12)
    H = vDBF_PS.af_heisenberg(N, 1, 2, 3, z=.1)
    # H = rand_operator(N, n_paulis=100)
    H = (H + H')*0.5
    cutoff(H, 1e-10)
    
    evals1 = eigvals(Matrix(H))
    evals2 = eigvals(Matrix(psdiag(H)))
    @printf(" ||H||  = %12.8f\n", psnorm(H))
    @printf(" ||Hd|| = %12.8f\n", psnorm(psdiag(H)))
    @printf(" ||Ho|| = %12.8f\n", psnorm(H - psdiag(H)))

    dt = 0.01
""" 
    Testing out different form of diagonal operatosrs 
    1. diag(H)
    2. random z Pauli operators
    3. projector onto 0 state
"""
    # D = rand_z_ops(N, n_paulis=4)
    # D = create_θ_projector(N, 1)

    for _ in 1:5000
        D = PauliStrings.diag(H)

        com = commutator(D, H)
        p = com.strings
        c = get_coeffs(com)
        for g in eachindex(p)
            G = p[g]
            θ = imag(c[g])
            # H = evolve_new(H, (G), dt*θ)
            H = vDBF_PS.evolve_fast(H, (G), dt*θ)

        end
        # cutoff(H, 1e-9)

    end 
    evals3 = eigvals(Matrix(H))
    evals4 = eigvals(Matrix(psdiag(H)))
    @printf(" %3s %12s %12s %12s %12s\n", "Idx", "H", "diag(H)", "U'HU", "diag(U'HU)")
    for i in 1:2^N
        @printf(" %3i %12.8f %12.8f %12.8f %12.8f\n", i, evals1[i], evals2[i], evals3[i], evals4[i])
        @test isapprox(evals1[i], evals3[i], atol=1e-3)
        @test isapprox(evals3[i], evals4[i], atol=1e-3)
    end

end

function temp()
    N = 4
    Random.seed!(12)
    H = vDBF_PS.af_heisenberg(N, 1, 2, 3)
    # H = rand_operator(N, n_paulis=100)
    H = (H + H')*0.5
    cutoff(H, 1e-10)
    H_TS = PauliStrings.OperatorTS{(4,)}(H)

    evals1 = eigvals(Matrix(H))
    evals2 = eigvals(Matrix(psdiag(H)))
    @printf(" ||H||  = %12.8f\n", psnorm(H))
    @printf(" ||Hd|| = %12.8f\n", psnorm(psdiag(H)))
    @printf(" ||Ho|| = %12.8f\n", psnorm(H - psdiag(H)))

    dt = 0.01
""" 
    Testing out different form of diagonal operatosrs 
    1. diag(H)
    2. random z Pauli operators
    3. projector onto 0 state
"""
    # D = rand_z_ops(N, n_paulis=4)
    # D = create_θ_projector(N, 1)

    for _ in 1:5000
        D = PauliStrings.diag(H_TS)

        com = commutator(D, H_TS)
        p = com.strings
        c = get_coeffs(com)
        for g in eachindex(p)
            G = p[g]
            θ = imag(c[g])
            # H = evolve_new(H, (G), dt*θ)
            H_TS = vDBF_PS.evolve_fast(H_TS, (G), dt*θ)

        end
        # cutoff(H, 1e-9)

    end 
    evals3 = eigvals(Matrix(resum(H_TS)))
    evals4 = eigvals(Matrix(psdiag(H_TS)))
    @printf(" %3s %12s %12s %12s %12s\n", "Idx", "H", "diag(H)", "U'HU", "diag(U'HU)")
    for i in 1:2^N
        @printf(" %3i %12.8f %12.8f %12.8f %12.8f\n", i, evals1[i], evals2[i], evals3[i], evals4[i])
        # @test isapprox(evals1[i], evals3[i], atol=1e-3)
        # @test isapprox(evals3[i], evals4[i], atol=1e-3)
    end
end

temp()