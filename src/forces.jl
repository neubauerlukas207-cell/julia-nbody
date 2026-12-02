"""
    ForceModel

Způsob výpočtu gravitačních zrychlení. Implementace: [`DirectSum`](@ref), [`BarnesHut`](@ref).
"""
abstract type ForceModel end

"""
    DirectSum()

Přesný součet přes všechny dvojice, O(N²). Využívá třetí Newtonův zákon (každá
dvojice se počítá jednou), takže celková hybnost se zachovává až na zaokrouhlení.
"""
struct DirectSum <: ForceModel end

"""
    accelerations!(acc, pos, mass, G, softening, model)

Spočítá gravitační zrychlení všech těles do `acc`:

    aᵢ = G Σⱼ mⱼ (rⱼ - rᵢ) / (|rⱼ - rᵢ|² + ε²)^{3/2}
"""
function accelerations!(
    acc::Vector{Vec{D}},
    pos::Vector{Vec{D}},
    mass::Vector{Float64},
    G::Float64,
    softening::Float64,
    ::DirectSum,
) where {D}
    n = length(pos)
    eps2 = softening^2
    fill!(acc, zero(Vec{D}))
    @inbounds for i in 1:(n-1)
        ri = pos[i]
        ai = acc[i]
        for j in (i+1):n
            d = pos[j] - ri
            r2 = dot(d, d) + eps2
            inv_r3 = 1 / (r2 * sqrt(r2))
            ai += (mass[j] * inv_r3) * d
            acc[j] -= (mass[i] * inv_r3) * d
        end
        acc[i] = ai
    end
    @inbounds for i in 1:n
        acc[i] *= G
    end
    return acc
end

accelerations!(acc, sys::System, model::ForceModel = DirectSum()) =
    accelerations!(acc, sys.pos, sys.mass, sys.G, sys.softening, model)

"""
    accelerations(sys, model = DirectSum())

Alokující varianta [`accelerations!`](@ref).
"""
accelerations(sys::System{D}, model::ForceModel = DirectSum()) where {D} =
    accelerations!(Vector{Vec{D}}(undef, nbodies(sys)), sys, model)
