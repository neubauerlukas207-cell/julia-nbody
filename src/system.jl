const Vec{D} = SVector{D,Float64}

"""
    System(pos, vel, mass; G = 1.0, softening = 0.0, t = 0.0)

Stav soustavy N těles v `D` rozměrech: polohy, rychlosti a hmotnosti, gravitační
konstanta `G`, Plummerovo změkčení `softening` (ε) a čas `t`.

Změkčení nahrazuje `1/r²` výrazem `r/(r² + ε²)^{3/2}`, takže blízká setkání
nevedou k nekonečným silám. S `softening = 0` je to přesná Newtonova gravitace.
"""
mutable struct System{D}
    pos::Vector{Vec{D}}
    vel::Vector{Vec{D}}
    mass::Vector{Float64}
    G::Float64
    softening::Float64
    t::Float64

    function System{D}(pos, vel, mass, G, softening, t) where {D}
        n = length(pos)
        length(vel) == n && length(mass) == n ||
            throw(DimensionMismatch("pos, vel a mass musí mít stejnou délku"))
        all(m -> m > 0 && isfinite(m), mass) ||
            throw(ArgumentError("hmotnosti musí být kladné a konečné"))
        G > 0 || throw(ArgumentError("G musí být kladné"))
        softening >= 0 || throw(ArgumentError("změkčení nesmí být záporné"))
        return new{D}(pos, vel, mass, G, softening, t)
    end
end

function System(
    pos::AbstractVector{<:SVector{D,<:Real}},
    vel::AbstractVector{<:SVector{D,<:Real}},
    mass::AbstractVector{<:Real};
    G::Real = 1.0,
    softening::Real = 0.0,
    t::Real = 0.0,
) where {D}
    return System{D}(
        collect(Vec{D}, pos),
        collect(Vec{D}, vel),
        collect(Float64, mass),
        Float64(G),
        Float64(softening),
        Float64(t),
    )
end

"""
    System(pos::AbstractMatrix, vel::AbstractMatrix, mass; kwargs...)

Pohodlnější konstruktor z matic `D × N` (jeden sloupec = jedno těleso).
"""
function System(pos::AbstractMatrix{<:Real}, vel::AbstractMatrix{<:Real}, mass; kwargs...)
    size(pos) == size(vel) || throw(DimensionMismatch("pos a vel musí mít stejný tvar"))
    D = size(pos, 1)
    p = [Vec{D}(col) for col in eachcol(pos)]
    v = [Vec{D}(col) for col in eachcol(vel)]
    return System(p, v, mass; kwargs...)
end

nbodies(sys::System) = length(sys.mass)
dimension(::System{D}) where {D} = D

Base.copy(sys::System{D}) where {D} =
    System{D}(copy(sys.pos), copy(sys.vel), copy(sys.mass), sys.G, sys.softening, sys.t)

function Base.show(io::IO, sys::System{D}) where {D}
    print(io, "System{$D}($(nbodies(sys)) těles, t = $(sys.t), G = $(sys.G), ε = $(sys.softening))")
end
