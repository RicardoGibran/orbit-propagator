# Exact reference trajectory via Kepler's equation (plan §2.4). Week 2, Day 12.

"""
    solve_kepler(M, e; tol=1e-14, maxiter=50)

Solve A - e sin A = M for the eccentric anomaly A with Newton's method.
"""
function solve_kepler(M, e; tol=1e-14, maxiter=50)
    M = mod2pi(M)
    f(A) = A - e * sin(A) - M 
    df(A)  = 1 - e * cos(A)
    A = e < 0.8 ? M : π

    for i = 1:maxiter
        A = A - f(A)/df(A)
        if abs(f(A)) < tol
            return A
        end
    end

    error("solve_kepler did not converge within tolerance")
end

"""
    kepler_state(t, a, e, μ) -> (r, v)

Exact state at time t for an orbit that starts at periapsis at t = 0.
"""
function kepler_state(t, a, e, μ)
    n = sqrt(μ / a^3)
    A = solve_kepler(n * t, e)

    r = a * SVector(cos(A) - e, sqrt(1 - e^2) * sin(A))
    v = (a*n)/(1 - e * cos(A)) * SVector(-sin(A), sqrt(1 - e^2) * cos(A))
    return r, v
end
