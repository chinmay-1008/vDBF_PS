using Optim


# C(x) = ||diag(U(x)' O U(x))||^2
#      = ||diag((cos(x/2)+isin(x/2)G) O (cos(x/2)-isin(x/2)G)) ||^2
#      = ||cos(x/2)^2diag(O) + sin(x/2)^2 diag(GOG) + isin(x/2)cos(x/2)diag([G,O]))||^2
#
#      = tr(cos(x/2)^2diag(O)' + sin(x/2)^2 diag(GOG)' - isin(x/2)cos(x/2)diag([G,O])')
#          *cos(x/2)^2diag(O) + sin(x/2)^2 diag(GOG) + isin(x/2)cos(x/2)diag([G,O])) )
function optimize_theta_diagonalization(O, G)
    N = qubitlength(O)

    function cost(θ)
        evolve_O = evolve(O, G, θ)
        diag_evolve = psdiag(evolve_O)
        # cost_val = PauliStrings.trace_product(diag_evolve', diag_evolve)/2^N # we normalize the cost function to make it more stable
        # @show cost_val
        cost_val = psnorm(diag_evolve)^2
        return real(cost_val)
    end

    negative_cost(θ) = -cost(θ)

    options = Optim.Options(
        x_reltol = 1e-12, # A tight relative tolerance for changes in the solution vector
        f_reltol = 1e-12, # A tight relative tolerance for changes in the objective function value
        g_tol = 1e-10,    # A tighter absolute tolerance for the gradient
    )
    result = optimize(negative_cost, 0.0, π)
    θ = result.minimizer

    # Make sure bounds are respected
    θ < π || throw(ErrorException)
    θ > 0 || throw(ErrorException)

    if cost(θ) < cost(0)
        @warn " optimal θ worse than zero" θ cost(θ)  cost(0) cost(θ) - cost(0) "resetting"
        θ = 0
    end
    stepsize = 1e-5
    # idx = argmax([cost(i*π) for i in 0:stepsize:1-stepsize])
    # θ = (idx-1) * stepsize * π
    if cost(θ+stepsize) > cost(θ) || cost(θ-stepsize) > cost(θ)
        @show cost(θ+stepsize) , cost(θ) , cost(θ-stepsize), θ
        @show cost(θ+stepsize) - cost(θ)
        @show cost(θ-stepsize) - cost(θ)
        throw(ErrorException) 
    end
    
    return θ, cost
end


function dbf_diag(Oin::AbstractOperator;             
            max_iter=10, thresh=1e-4, verbose=1, conv_thresh=1e-3,
            evolve_coeff_thresh=1e-12,
            evolve_weigth_thresh=20,
            search_n_top=1000,
            extra_diag=nothing)
            
    N = qubitlength(Oin)
    O = deepcopy(Oin)
    generators = Vector{PauliString}([])
    angles = Vector{Float64}([])
    norm_old = psnorm(psdiag(O))

    G_old = PauliString{N}
    verbose < 1 || @printf(" %6s %12s %12s %12s %12s G\n", "Iter", "θ", "|O|", "|diag(O)|", "len(O)")

    for iter in 1:max_iter
        S = psdiag(O)

        SO_OS = commutator(S, O)

        if length(SO_OS) == 0
            @warn " No search direction found. Increase `n_top` or decrease `clip`"
            break
        end

        idx = argmax(abs.(SO_OS.coeffs))
        coeff = SO_OS.coeffs[idx]
        G = SO_OS.strings[idx]

        θi, costi = optimize_theta_diagonalization(O,G)
        push!(generators, G)
        push!(angles, θi)

        O = evolve(O,G,θi)
        cutoff(O,evolve_coeff_thresh)
        norm_new = psnorm(psdiag(O))

        verbose < 1 || @printf(" %6i %12.8f %12.8f %12.8f %12i", iter, θi, psnorm(O), norm_new, length(O))
        verbose < 1 || @printf(" %s", string(G))
        verbose < 1 || @printf("\n")
        if G == G_old
            @warn " Operator repeated" string(G) string(G_old) θi
            break
        end
        
        if norm_new < norm_old
            @warn " Norm increased?" norm_new norm_old norm_new-norm_old
            break
        end
        if iter == max_iter
            @warn " Not converged" iter max_iter
        end
        
        norm_old = norm_new
        G_old = G
    end

    return O, generators, angles

end

