# Equations of motion for the planar two-body problem (relative coordinates).

function acceleration(r, μ)
    return -μ * r/ norm(r)^3
end

function state_derivative(r, v, μ)
    a = acceleration(r, μ)
    return SVector(v[1], v[2], a[1], a[2])
end