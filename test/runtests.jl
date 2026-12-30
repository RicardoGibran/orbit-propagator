using Test
using StaticArrays
using LinearAlgebra
using ComputationalOrbitalDynamics

@testset "ComputationalOrbitalDynamics" begin

    @testset "dynamics" begin
        r = SVector(1.0, 0.0)
        @test acceleration(r, 1.0) ≈ SVector(-1.0, 0.0)
        # inverse-square: doubling r quarters |a|
        @test norm(acceleration(2r, 1.0)) ≈ norm(acceleration(r, 1.0)) / 4
    end

    @testset "initial conditions" begin
         @test orbital_period(1.0, 1.0) ≈ 2π
         r0, v0 = periapsis_state(1.0, 0.0, 1.0)
         @test r0 ≈ SVector(1.0, 0.0) && v0 ≈ SVector(0.0, 1.0)
    end

    @testset "diagnostics" begin
         r0, v0 = SVector(1.0, 0.0), SVector(0.0, 1.0)
         @test energy(r0, v0, 1.0) ≈ -0.5
         @test angular_momentum(r0, v0) ≈ 1.0
         @test eccentricity(r0, v0, 1.0) ≈ 0.0 atol=1e-14
    end

    @testset "Forward Euler one step" begin
         r1, v1 = advance(ForwardEuler(), SVector(1.0, 0.0), SVector(0.0, 1.0), 0.1, 1.0)
         @test r1 ≈ SVector(1.0, 0.1)
         @test v1 ≈ SVector(-0.1, 1.0)
    end

    @testset "initial invariants on an ellipse" begin
        a, e, μ = 2.0, 0.5, 1.5
        r0, v0 = periapsis_state(a, e, μ)
        @test energy(r0, v0, μ) ≈ -μ / (2a)
        @test angular_momentum(r0, v0) ≈ sqrt(μ * a * (1-e^2))
        @test eccentricity(r0, v0, μ) ≈ e
    end

    @testset "Kepler's equation" begin
        for e in (0.0, 0.5, 0.9), M in (0.1, 1.0, 3.0, 6.0)
            A = solve_kepler(M, e)
            @test A - e * sin(A) ≈ M
        end
    end

    @testset "exact state returns after one period" begin
        a, e, μ = 2.0, 0.5, 1.5
        r0, v0 = periapsis_state(a, e, μ)
        r, v = kepler_state(orbital_period(a, μ), a, e, μ)
        @test r ≈ r0 atol=1e-10
        @test v ≈ v0 atol=1e-10
    end

    # Halving h should divide the error by 2^order. Measured at half a period:
    # over a full period symplectic Euler's leading errors cancel and it looks second order.
    @testset "timestep refinement" begin
        a, e, μ = 2.0, 0.5, 1.5
        r0, v0 = periapsis_state(a, e, μ)
        T = orbital_period(a, μ)
        r_exact, v_exact = kepler_state(T / 2, a, e, μ)

        # error at t = T/2 using N steps per period
        function final_error(method, N)
            traj = propagate(method, r0, v0, T / N, N ÷ 2; μ)
            return sqrt(norm(traj.r[end] - r_exact)^2 + norm(traj.v[end] - v_exact)^2)
        end

        for (method, order) in ((ForwardEuler(), 1), (SymplecticEuler(), 1),
                                (ExplicitMidpoint(), 2), (VelocityVerlet(), 2), (RK4(), 4))
            ratio = final_error(method, 400) / final_error(method, 800)
            @test ratio ≈ 2^order rtol=0.1
        end
    end

    @testset "symplectic methods conserve angular momentum" begin
        a, e, μ = 2.0, 0.5, 1.5
        r0, v0 = periapsis_state(a, e, μ)
        h = orbital_period(a, μ) / 100
        for method in (SymplecticEuler(), VelocityVerlet())
            traj = propagate(method, r0, v0, h, 10 * 100; μ)
            L = angular_momentum.(traj.r, traj.v)
            @test maximum(abs.(L .- L[1])) < 1e-12
        end
    end
end
