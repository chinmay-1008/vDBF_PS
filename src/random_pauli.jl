using Random

function rand_operator(N; n_paulis = 2)
    O = Operator(N)
    for _ in 1:n_paulis
        p = PauliString{N}(rand(0:Int128(2)^N-1), rand(0:Int128(2)^N-1))
        c = rand(ComplexF64)
        O += c, string(p)
    end
    return O
end

function rand_z_ops(N; n_paulis = 2)
    O = Operator(N)
    for _ in 1:n_paulis
        p = PauliString{N}(rand(0:Int128(2)^N-1), 0)
        c = rand(Float64)
        O += c, string(p)
    end
    return O
end
 