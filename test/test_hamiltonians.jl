using Test
using vDBF_PS
using PauliStrings

@testset "Hamiltonian tests" begin
    N = 5
    @info "Testing 1D Heisenberg Hamiltonian"

    H = vDBF_PS.af_heisenberg(N, -1.0, -1.0, -1.0; x = 0.1)

    @test !isempty(H.strings)
    @test length(H.strings) == length(H.coeffs)

    @info "Hamiltonian:" H
end