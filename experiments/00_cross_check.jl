using ComputationalOrbitalDynamics
using OrdinaryDiffEq
using StaticArrays
using LinearAlgebra

# a numerical cross check with OrdinaryDiffEq

a, e, μ = 1.0, 0.9, 1.0
r0, v0 = periapsis_state(a, e, μ)
T = orbital_period(a, μ)
u0 = SVector(r0[1], r0[2], v0[1], v0[2])
f(u,p,t) = state_derivative(u[SVector(1,2)], u[SVector(3,4)], μ)

prob = ODEProblem(f, u0, (0.0, T))
sol = solve(prob, Vern9(); abstol=1e-12, reltol=1e-12)

ts = range(0, T, length=101)

r_errors = Float64[]
v_errors = Float64[]

for t in ts 
    r, v = kepler_state(t, a, e, μ)
    u = sol(t)

    r_error = norm(r - u[SVector(1,2)])
    push!(r_errors, r_error)
    v_error = norm(v - u[SVector(3,4)])
    push!(v_errors, v_error)
end

println("Largest position difference: ", maximum(r_errors))
println("Largest velocity difference: ", maximum(v_errors))