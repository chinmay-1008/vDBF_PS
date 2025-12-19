using PauliStrings
using LinearAlgebra


"""
    evolve(O::PauliSum{N, T}, G::PauliBasis{N}, θ::Real)

Evolve the `O` by `G` 
O(θ) = exp(i θ/2 G) O exp(-i θ/2 G)

if [G,O] == 0
    O(θ) = O 
else
    O(θ) = O cos(θ) + i sin(θ) G*O
"""

function evolve(O::Operator, G, θ::Real)
    N = qubitlength(O)
    _cos = cos(θ)
    _sin = 1im*sin(θ)
    cos_branch = deepcopy(O) 
    sin_branch = Operator(N)
    pauli = O.strings
    coeff = get_coeffs(O)

    for i in eachindex(pauli)

        if abs(commutator(pauli[i],G)[2]) > 1e-10

            cos_branch.coeffs[i] *= _cos

            tmp =  G * Operator(pauli[i]) * coeff[i] * _sin 

            sin_branch += tmp # slowest part of the code
        end
    end
    cos_branch+= sin_branch
    return cos_branch 
end
# need to find a way to make this faster

function evolve_fast(O::Union{Operator, OperatorTS}, G, θ::Real)
    N = qubitlength(O)
    _cos = cos(θ)
    _sin = 1im*sin(θ)

    cos_branch = deepcopy(O)
    sin_dict = PauliStrings.emptydict(O)   # accumulator

    pauli = O.strings
    coeff = get_coeffs(O)

    @inbounds for i in eachindex(pauli)
        # compute commutator ONCE
        _, c = commutator(pauli[i], G)

        if abs(c) > 1e-10
            # cosine branch
            cos_branch.coeffs[i] *= _cos

            # sine branch contribution
            tmp = G * Operator(pauli[i]) * coeff[i] * _sin

            # INLINE ADD: avoid sin_branch += tmp
            ps, cs = tmp.strings, tmp.coeffs
            for j in eachindex(ps)
                setwith!(+, sin_dict, ps[j], cs[j])
            end
        end
    end
    # Reduced the allocations
    sin_branch = typeof(O)(collect(keys(sin_dict)), collect(values(sin_dict)))
    return cos_branch + sin_branch
end

