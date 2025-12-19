using Test
using Random
using LinearAlgebra
using PauliStrings
using vDBF_PS


Random.seed!(2)

@testset "test_evolve" begin

    N = 8
    O = rand_operator(N, n_paulis = 100)
    O += O'
    # @show O 
    # @show norm(LinearAlgebra.diag(Matrix(O)))
    @test norm(LinearAlgebra.diag(Matrix(O))) ≈ norm(Matrix(psdiag(O)))

    G = rand_operator(N, n_paulis=1).strings[1]
    @show psnorm(O)
    @show G
    r = rand()
    @show psnorm(evolve(O, G, r))
    @test psnorm(O) ≈ psnorm(evolve(O, G, r))

    θ = rand()
    U = exp(Matrix(-1im * θ/2 * Matrix(G)))
    @show norm(Matrix(evolve(O,G,θ)))
    @show norm(Matrix(O))
    @show norm(U'*Matrix(O)*U)

    @test norm(Matrix(evolve(O,G,θ)) -  U'*Matrix(O)*U) < 1e-13


end