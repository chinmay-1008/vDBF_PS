using PauliStrings
using vDBF_PS
# using LinearAlgebra
using Random
using Test
using Printf

@testset "theta_opt" begin
    Random.seed!(8)

    N = 7
    O = rand_operator(N, n_paulis=100)
    O += O'
    G = rand_operator(N, n_paulis=1).strings[1]
    @show G
    step = .0001

    θ_diag, cost_diag = vDBF_PS.optimize_theta_diagonalization(O,G)
    @show θ_diag, cost_diag(θ_diag)


    for i in 0:.1:1
        θ = i*2π
        cost1_ref = psnorm(psdiag(evolve(O,G,θ)))^2

        cost1_test = cost_diag(θ)
        @printf(" %5.2f %12.8f %12.8f \n", θ, real(cost1_ref), cost1_test)

        # Make sure the give the correct values
        @test abs(cost1_ref - cost1_test) < 1e-12

        # Make sure we have correct periodicity
        @test abs(cost_diag(θ) - cost_diag(θ + π)) < 1e-12 

    end
    # Make sure the optimal values are correctly found
    @test cost_diag(θ_diag) - cost_diag(θ_diag + step) >= 0
    @test cost_diag(θ_diag) - cost_diag(θ_diag - step) >= 0
end 