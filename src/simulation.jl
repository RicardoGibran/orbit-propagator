# Fixed-step time loop. Independent of plotting.

"""
    Trajectory

Output of `propagate`: times `t`, positions `r`, velocities `v`, and a `status`
(`:ok`, or `:escaped` if the orbit left the bound region, so failed runs stay visible).
"""
struct Trajectory{T}
    t::Vector{T}
    r::Vector{SVector{2,T}}
    v::Vector{SVector{2,T}}
    status::Symbol
end

"""
    propagate(method, r0, v0, h, nsteps; μ=1.0, rmax=1e3) -> Trajectory

Take `nsteps` steps of size `h`, saving every state. Stops early with
status `:escaped` if |r| exceeds `rmax` or the state stops being finite.
"""
function propagate(method::Integrator, r0::SVector{2,T}, v0::SVector{2,T}, h, nsteps;
                   μ=one(T), rmax=T(1e3)) where {T}
    t = Vector{T}(undef, nsteps + 1)
    rs = Vector{SVector{2,T}}(undef, nsteps + 1)
    vs = Vector{SVector{2,T}}(undef, nsteps + 1)
    t[1], rs[1], vs[1] = zero(T), r0, v0

    r, v = r0, v0
    for n in 1:nsteps
        r, v = advance(method, r, v, h, μ)
        t[n+1], rs[n+1], vs[n+1] = n * h, r, v
        if !(all(isfinite, r) && all(isfinite, v)) || norm(r) > rmax
            return Trajectory(t[1:n+1], rs[1:n+1], vs[1:n+1], :escaped)
        end
    end
    return Trajectory(t, rs, vs, :ok)
end
