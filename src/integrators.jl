"""
    Integrator

Numerická metoda pro posun soustavy o krok `dt`. Implementace: [`Euler`](@ref),
[`VelocityVerlet`](@ref), [`RK4`](@ref).
"""
abstract type Integrator end

"""
    Euler()

Explicitní Eulerova metoda, řád 1, jedno vyhodnocení sil na krok. Není symplektická:
energie systematicky ujíždí a dráhy se rozmotávají ven.
"""
struct Euler <: Integrator end

"""
    VelocityVerlet()

Rychlostní Verlet (kick–drift–kick), řád 2, jedno vyhodnocení sil na krok.
Je symplektický a časově reverzibilní: chyba energie zůstává omezená i po mnoha
oběhách a u centrálních sil se přesně zachovává moment hybnosti.
"""
struct VelocityVerlet <: Integrator end

"""
    RK4()

Klasická Rungeova–Kuttova metoda řádu 4, čtyři vyhodnocení sil na krok. Velmi
přesná na krátkých časech, ale není symplektická – energie pomalu ujíždí.
"""
struct RK4 <: Integrator end

order(::Euler) = 1
order(::VelocityVerlet) = 2
order(::RK4) = 4

"""
    Simulation(sys, integrator = VelocityVerlet(), model = DirectSum())

Spojí soustavu, integrátor a model sil a drží pracovní pole, aby kroky nealokovaly.
Soustava `sys` se mění na místě.
"""
mutable struct Simulation{D,I<:Integrator,F<:ForceModel}
    const sys::System{D}
    const integrator::I
    const model::F
    const acc::Vector{Vec{D}}
    const tmp::Vector{Vec{D}}
    const k::NTuple{4,Vector{Vec{D}}}
    acc_valid::Bool  # platí acc pro aktuální polohy? (Verlet ho přenáší mezi kroky)
end

function Simulation(
    sys::System{D},
    integrator::Integrator = VelocityVerlet(),
    model::ForceModel = DirectSum(),
) where {D}
    n = nbodies(sys)
    alloc() = Vector{Vec{D}}(undef, n)
    return Simulation(sys, integrator, model, alloc(), alloc(), ntuple(_ -> alloc(), 4), false)
end

function forces!(sim::Simulation, acc, pos)
    sys = sim.sys
    return accelerations!(acc, pos, sys.mass, sys.G, sys.softening, sim.model)
end

"""
    step!(sim, dt)

Posune simulaci o jeden krok délky `dt`.
"""
function step!(sim::Simulation{D,Euler}, dt::Real) where {D}
    sys = sim.sys
    x, v, a = sys.pos, sys.vel, sim.acc
    forces!(sim, a, x)
    @inbounds for i in eachindex(x)
        x[i] += dt * v[i]
        v[i] += dt * a[i]
    end
    sim.acc_valid = false
    sys.t += dt
    return sim
end

function step!(sim::Simulation{D,VelocityVerlet}, dt::Real) where {D}
    sys = sim.sys
    x, v, a = sys.pos, sys.vel, sim.acc
    sim.acc_valid || forces!(sim, a, x)
    h = dt / 2
    @inbounds for i in eachindex(x)
        v[i] += h * a[i]   # půl kopnutí
        x[i] += dt * v[i]  # posun
    end
    forces!(sim, a, x)
    @inbounds for i in eachindex(x)
        v[i] += h * a[i]   # druhé půl kopnutí
    end
    sim.acc_valid = true
    sys.t += dt
    return sim
end

function step!(sim::Simulation{D,RK4}, dt::Real) where {D}
    sys = sim.sys
    x, v, xt = sys.pos, sys.vel, sim.tmp
    a1, a2, a3, a4 = sim.k
    h = dt / 2
    # stav y = (x, v), y' = (v, a(x))
    forces!(sim, a1, x)
    @inbounds for i in eachindex(x)
        xt[i] = x[i] + h * v[i]
    end
    forces!(sim, a2, xt)
    @inbounds for i in eachindex(x)
        xt[i] = x[i] + h * (v[i] + h * a1[i])
    end
    forces!(sim, a3, xt)
    @inbounds for i in eachindex(x)
        xt[i] = x[i] + dt * (v[i] + h * a2[i])
    end
    forces!(sim, a4, xt)
    @inbounds for i in eachindex(x)
        v1 = v[i]
        v2 = v1 + h * a1[i]
        v3 = v1 + h * a2[i]
        v4 = v1 + dt * a3[i]
        x[i] += (dt / 6) * (v1 + 2 * v2 + 2 * v3 + v4)
        v[i] += (dt / 6) * (a1[i] + 2 * a2[i] + 2 * a3[i] + a4[i])
    end
    sim.acc_valid = false
    sys.t += dt
    return sim
end

"""
    run!(sim, dt, nsteps; save_every = 0) -> NamedTuple

Provede `nsteps` kroků. Každých `save_every` kroků (a na začátku a konci) uloží čas,
celkovou energii, hybnost a moment hybnosti; s `save_every = 0` jen začátek a konec.
Když `save_positions = true`, ukládá i kopie poloh (pro grafy a animace).

Vrací `(; t, energy, momentum, angular_momentum, positions, max_energy_error, max_momentum_drift)`,
kde chyby jsou relativní změna energie a absolutní změna hybnosti proti začátku.
"""
function run!(
    sim::Simulation{D},
    dt::Real,
    nsteps::Integer;
    save_every::Integer = 0,
    save_positions::Bool = false,
) where {D}
    nsteps >= 0 || throw(ArgumentError("nsteps nesmí být záporné"))
    sys = sim.sys
    ts = Float64[]
    energy = Float64[]
    mom = Vec{D}[]
    angmom = typeof(angular_momentum(sys))[]
    positions = Vector{Vec{D}}[]

    function record()
        push!(ts, sys.t)
        push!(energy, total_energy(sys))
        push!(mom, momentum(sys))
        push!(angmom, angular_momentum(sys))
        save_positions && push!(positions, copy(sys.pos))
        return nothing
    end

    record()
    for s in 1:nsteps
        step!(sim, dt)
        if s == nsteps || (save_every > 0 && s % save_every == 0)
            record()
        end
    end

    E0, P0 = energy[1], mom[1]
    max_energy_error = maximum(E -> abs((E - E0) / E0), energy)
    max_momentum_drift = maximum(P -> norm(P - P0), mom)
    return (;
        t = ts,
        energy,
        momentum = mom,
        angular_momentum = angmom,
        positions,
        max_energy_error,
        max_momentum_drift,
    )
end
