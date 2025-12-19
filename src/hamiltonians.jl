# This is to generate heisenberg 1D periodic hamiltonian

function af_heisenberg(N, Jx, Jy, Jz; x=0, y=0, z=0, periodic=true)
    H = Operator(N)
    for i in 0:N-1
        if i < N - 1 || periodic
            H += Jx/4,  "X", i+1, "X", (i+1)%(N)+1
            H += Jy/4,  "Y", i+1, "Y", (i+1)%(N)+1
            H += Jz/4,  "Z", i+1, "Z", (i+1)%(N)+1
        end 
    end 
    for i in 1:N
        H += x/2, "X", i
        H += y/2, "Y", i
        H += z/2, "Z", i
    end 
    return H
end