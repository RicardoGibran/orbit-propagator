# Exact reference trajectory via Kepler's equation (plan §2.4). Week 2, Day 12.

"""
    solve_kepler(M, e; tol=1e-14, maxiter=50)

Solve A - e sin A = M for the eccentric anomaly A with Newton's method.
"""
function solve_kepler(M, e; tol=1e-14, maxiter=50)
    # TODO
    error("solve_kepler not implemented yet")
end

"""
    kepler_state(t, a, e, μ) -> (r, v)

Exact state at time t for an orbit that starts at periapsis at t = 0.
"""
function kepler_state(t, a, e, μ)
    # TODO
    error("kepler_state not implemented yet")
end
