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

    # @testset "diagnostics" begin
    #     r0, v0 = SVector(1.0, 0.0), SVector(0.0, 1.0)
    #     @test energy(r0, v0, 1.0) ≈ -0.5
    #     @test angular_momentum(r0, v0) ≈ 1.0
    #     @test eccentricity(r0, v0, 1.0) ≈ 0.0 atol=1e-14
    # end

    # @testset "Forward Euler one step" begin
    #     r1, v1 = advance(ForwardEuler(), SVector(1.0, 0.0), SVector(0.0, 1.0), 0.1, 1.0)
    #     @test r1 ≈ SVector(1.0, 0.1)
    #     @test v1 ≈ SVector(-0.1, 1.0)
    # end
end
