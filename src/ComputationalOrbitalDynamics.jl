"""
    ComputationalOrbitalDynamics

Numerical integrators and diagnostics for the planar Kepler problem.
Positions and velocities are 2D `SVector`s; all units are dimensionless (μ = a = 1 by default).
"""
module ComputationalOrbitalDynamics

using LinearAlgebra
using StaticArrays

include("dynamics.jl")
include("initial_conditions.jl")
include("analytical_solution.jl")
include("integrators.jl")
include("diagnostics.jl")
include("simulation.jl")

# dynamics
export acceleration, state_derivative
# initial conditions
export periapsis_state, orbital_period
# reference solution
export solve_kepler, kepler_state
# integrators
export Integrator, ForwardEuler, SymplecticEuler, ExplicitMidpoint, VelocityVerlet, RK4, advance
# diagnostics
export energy, angular_momentum, eccentricity_vector, eccentricity
# simulation
export Trajectory, propagate

end # module
