using vDBF_PS
using PauliStrings
using LinearAlgebra
using Test

@testset "vDBF_PS.jl" begin

    include("test_hamiltonians.jl")
    include("test_diag_dbf.jl")
    include("test_evolve.jl")
    include("test_opt_diag_dbf.jl")
    include("test_theta_opt.jl")

end