using ComputationalOrbitalDynamics
using CairoMakie

# Each method will be ran for ten periods. We will analyze the
# orbit, looking at orbital expansion/decay, distortion, numerical 
# escape, etc.

a, e, μ = 1.0, 0.5, 1.0
T = orbital_period(a, μ)
h = T / 100

r0, v0 = periapsis_state(a, e, μ)
methods = (ForwardEuler(), SymplecticEuler(), ExplicitMidpoint(), VelocityVerlet(), RK4())
positions = [(1,1), (1,2), (1,3), (2,1), (2,2)] # row, column for plots

fig = Figure(size=(1200, 800))
axes = Axis[]

for (method, (row, col)) in zip(methods, positions)
    ax = Axis(fig[row, col]; aspect=DataAspect(), title=string(nameof(typeof(method))))
    traj = propagate(method, r0, v0, h, 1000; μ)
    θ = range(0, 2π, 401)
    rθ = a * (1-e^2) ./ (1 .+ e * cos.(θ))

    push!(axes, ax)
    lines!(ax, first.(traj.r), last.(traj.r); linewidth=1, label="Numerical")
    lines!(ax, rθ .* cos.(θ), rθ .* sin.(θ); color=:grey, linestyle=:dash, label="Exact")
    scatter!(ax, [0], [0]; color=:orange, markersize=15, label="Central Body")
    scatter!(ax, [r0[1]], [r0[2]]; color=:red, label="Start")
end

Legend(fig[2,3], axes[1]; tellwidth=false)
save("results/figures/01_trajectories.png", fig)