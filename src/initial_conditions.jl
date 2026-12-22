# Initial states from orbital elements (plan §2.2).

"""
    orbital_period(a, μ)

T = 2π √(a³/μ).
"""
function orbital_period(a, μ)
    T = 2*π * sqrt(a^3 / μ)
    return T
end

"""
    periapsis_state(a, e, μ) -> (r0, v0)

Start at periapsis on the +x axis, moving in +y:
r_p = a(1-e),  v_p = √(μ(1+e) / (a(1-e))).
Return two `SVector{2}`s.
"""
function periapsis_state(a, e, μ)
    r_p = a*(1-e)
    v_p = sqrt((μ * (1+e)) / r_p)
    r0 = SVector(r_p, 0.0)
    v0 = SVector(0.0, v_p) # moving in +y
    return r0, v0
end
