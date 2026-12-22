# Conserved quantities and errors (plan §2.3). Day 6.

"""
    energy(r, v, μ)

Specific mechanical energy E = |v|²/2 - μ/|r|.
"""
function energy(r, v, μ)
    # TODO
    error("energy not implemented yet")
end

"""
    angular_momentum(r, v)

Out-of-plane specific angular momentum L = x v_y - y v_x.
"""
function angular_momentum(r, v)
    # TODO
    error("angular_momentum not implemented yet")
end

"""
    eccentricity_vector(r, v, μ)

e = ((|v|² - μ/|r|) r - (r·v) v) / μ. Avoids cancellation near e = 0.
"""
function eccentricity_vector(r, v, μ)
    # TODO
    error("eccentricity_vector not implemented yet")
end

eccentricity(r, v, μ) = norm(eccentricity_vector(r, v, μ))