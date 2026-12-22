# Equations of motion for the planar two-body problem (relative coordinates).

function acceleration(r, μ)
    return -μ * r/ norm(r)^3
end
