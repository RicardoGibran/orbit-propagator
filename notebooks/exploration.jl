# Scratchpad. Run line by line in the REPL (or VS Code with Shift+Enter).
# Revise picks up edits in src/ without restarting Julia.

using Revise
using ComputationalOrbitalDynamics
using StaticArrays
using CairoMakie

μ = 1.0
r0, v0 = SVector(1.0, 0.0), SVector(0.0, 1.0)
T = 2π
h = T / 100
traj = propagate(SymplecticEuler(), r0, v0, h, 10 * 100; μ)

fig = Figure()
ax = Axis(fig[1, 1]; aspect=DataAspect(), title="SymplecticEuler, 10 periods, h = T/100")
θ = range(0, 2π, 400)
lines!(ax, cos.(θ), sin.(θ); color=:gray, linestyle=:dash, label="exact (unit circle)")
lines!(ax, first.(traj.r), last.(traj.r); label="Forward Euler")
scatter!(ax, [0.0], [0.0]; color=:black, markersize=8)
axislegend(ax)
fig
