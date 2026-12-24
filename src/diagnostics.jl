# Conserved quantities and errors

using LinearAlgebra

"""
    energy(r, v, μ)

Specific mechanical energy E = |v|²/2 - μ/|r|.
"""
function energy(r, v, μ)
    E = norm(v)^2 / 2 - μ / norm(r)
    return E
end

"""
    angular_momentum(r, v)

Out-of-plane specific angular momentum L = x v_y - y v_x.
"""
function angular_momentum(r, v)
    x, y = r
    vx, vy = v
    L = x * vy - y * vx
    return L
end

"""
    eccentricity_vector(r, v, μ)

e = ((|v|² - μ/|r|) r - (r·v) v) / μ. Avoids cancellation near e = 0.
"""
function eccentricity_vector(r, v, μ)
    e = ((norm(v)^2 - μ/norm(r)) * r - dot(r, v) * v) / μ
    return e
end

eccentricity(r, v, μ) = norm(eccentricity_vector(r, v, μ))