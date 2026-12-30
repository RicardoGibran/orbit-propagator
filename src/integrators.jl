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
    k1 = state_derivative(r, v, μ)
    r_mid = r .+ h/2 * k1[SVector(1,2)]
    v_mid = v .+ h/2 * k1[SVector(3,4)]
    k2 = state_derivative(r_mid, v_mid, μ)
    r_new = r .+ h * k2[SVector(1,2)]
    v_new = v .+ h * k2[SVector(3,4)]
    return r_new, v_new
end

# half kick, drift, half kick
function advance(::VelocityVerlet, r, v, h, μ)
    v_kick = v + h/2 * acceleration(r, μ)
    r_new = r + h * v_kick
    v_new = v_kick + h/2 * acceleration(r_new, μ)
    return r_new, v_new
end

# classical 4-stage Runge–Kutta on u = (r, v)
function advance(::RK4, r, v, h, μ)
    k1 = state_derivative(r, v, μ)
    r_1 = r .+ h/2 * k1[SVector(1,2)]
    v_1 = v .+ h/2 * k1[SVector(3,4)]

    k2 = state_derivative(r_1, v_1, μ)
    r_2 = r .+ h/2 * k2[SVector(1,2)]
    v_2 = v .+ h/2 * k2[SVector(3,4)]

    k3 = state_derivative(r_2, v_2, μ)
    r_3 = r .+ h * k3[SVector(1,2)]
    v_3 = v .+ h * k3[SVector(3,4)]

    k4 = state_derivative(r_3, v_3, μ)
    r_new = r .+ h/6 * (k1[SVector(1,2)] + 2 * (k2[SVector(1,2)] + 
            k3[SVector(1,2)]) + k4[SVector(1,2)])
    v_new = v .+ h/6 * (k1[SVector(3,4)] + 2 * (k2[SVector(3,4)] + 
            k3[SVector(3,4)]) + k4[SVector(3,4)])

    return r_new, v_new
end
