"""
    NBody

Gravitační simulace N těles v libovolném počtu rozměrů (typicky 2D a 3D).

- síly: přímý součet `DirectSum` (O(N²)) nebo strom `BarnesHut` (O(N log N)),
- integrátory: `Euler`, `VelocityVerlet` a `RK4`,
- diagnostika: energie, hybnost, moment hybnosti, těžiště,
- počáteční podmínky: Keplerova dráha, osmička tří těles, Plummerova koule, disková galaxie.
"""
module NBody

using LinearAlgebra: cross, dot, norm
using Random: AbstractRNG, default_rng
using StaticArrays: SVector

export System, nbodies, dimension
export ForceModel, DirectSum, BarnesHut, accelerations, accelerations!
export Tree, build_tree
export Integrator, Euler, VelocityVerlet, RK4, Simulation, step!, run!
export kinetic_energy, potential_energy, total_energy, momentum, angular_momentum, center_of_mass
export kepler_two_body, kepler_period, figure_eight, figure_eight_period
export plummer_sphere, disk_galaxy, merge_systems

include("system.jl")
include("forces.jl")
include("barneshut.jl")
include("integrators.jl")
include("diagnostics.jl")
include("initial.jl")

end # module
