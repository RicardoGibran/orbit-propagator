# One-step updates (plan §3). Each method is a type, and `advance` dispatches on it:
#
#     r_new, v_new = advance(ForwardEuler(), r, v, h, μ)
#
# Adding a method = define a new struct and one new `advance` method.

abstract type Integrator end

struct ForwardEuler     <: Integrator end
struct SymplecticEuler  <: Integrator end
struct ExplicitMidpoint <: Integrator end
struct VelocityVerlet   <: Integrator end
struct RK4              <: Integrator end

"""
    advance(method, r, v, h, μ) -> (r_new, v_new)

Advance one timestep h with the given integrator.
"""
function advance end

function advance(::ForwardEuler, r, v, h, μ)
    a = acceleration(r, μ)
    r_new = r + h * v
    v_new = v + h * a
    return r_new, v_new
end

function advance(::SymplecticEuler, r, v, h, μ)
    a = acceleration(r, μ)
    v_new = v + h * a
    r_new = r + h * v_new
    return r_new, v_new
end

# k1 = f(u),  k2 = f(u + h k1/2),  u_{n+1} = u + h k2   (use state_derivative)
function advance(::ExplicitMidpoint, r, v, h, μ)
    # TODO
    error("ExplicitMidpoint not implemented yet")
end

# half kick, drift, half kick
function advance(::VelocityVerlet, r, v, h, μ)
    # TODO
    error("VelocityVerlet not implemented yet")
end

# classical 4-stage Runge–Kutta on u = (r, v)
function advance(::RK4, r, v, h, μ)
    # TODO
    error("RK4 not implemented yet")
end
