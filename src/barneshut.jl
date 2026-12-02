"""
    BarnesHut(θ = 0.5)

Aproximace sil stromem (quadtree ve 2D, octree ve 3D), O(N log N).

Prostor se rekurzivně dělí na 2ᴰ podbuněk, dokud v každém listu není nejvýš jedno
těleso. Každá buňka zná svou hmotnost a těžiště. Při výpočtu síly na těleso se
vzdálená buňka (velikost `s`, vzdálenost těžiště `r`, `s/r < θ`) nahradí jedním
bodem v jejím těžišti; jinak se otevře a projdou se její děti.

`θ = 0` neotevře nikdy nic aproximativně, výsledek je pak přesný přímý součet.
"""
struct BarnesHut <: ForceModel
    θ::Float64
    function BarnesHut(θ::Real = 0.5)
        θ >= 0 || throw(ArgumentError("θ nesmí být záporné"))
        return new(Float64(θ))
    end
end

# Hloubka, pod kterou se buňky už nedělí (tělesa ve stejném bodě skončí ve společném listu).
const MAX_DEPTH = 64

"""
    Tree{D}

Strom Barnes–Hut uložený po sloupcích: uzel `k` má střed `center[k]`, poloviční
hranu `half[k]`, hmotnost `mass[k]` a těžiště `com[k]`. Děti vnitřního uzlu jsou
uložené za sebou od indexu `first_child[k]`, list má `first_child[k] == 0` a jeho
tělesa tvoří řetězec `first_body[k] → next_body[...] → … → 0`.
"""
struct Tree{D}
    center::Vector{Vec{D}}
    half::Vector{Float64}
    mass::Vector{Float64}
    com::Vector{Vec{D}}
    first_child::Vector{Int}
    first_body::Vector{Int}
    next_body::Vector{Int}
end

Base.length(t::Tree) = length(t.half)

function push_node!(t::Tree{D}, center::Vec{D}, half::Float64) where {D}
    push!(t.center, center)
    push!(t.half, half)
    push!(t.mass, 0.0)
    push!(t.com, zero(Vec{D}))
    push!(t.first_child, 0)
    push!(t.first_body, 0)
    return length(t.half)
end

# Index podbuňky (0 … 2ᴰ-1): bit d je 1, když p leží v kladné polovině osy d.
@inline function child_offset(c::Vec{D}, p::Vec{D}) where {D}
    k = 0
    for d in 1:D
        if p[d] >= c[d]
            k |= 1 << (d - 1)
        end
    end
    return k
end

function subdivide!(t::Tree{D}, node::Int) where {D}
    h = t.half[node] / 2
    c = t.center[node]
    first = length(t.half) + 1
    for k in 0:(2^D-1)
        offset = Vec{D}(ntuple(d -> ((k >> (d - 1)) & 1) == 1 ? h : -h, D))
        push_node!(t, c + offset, h)
    end
    t.first_child[node] = first
    return t
end

function insert_body!(t::Tree, pos, mass, i::Int)
    p = pos[i]
    m = mass[i]
    node = 1
    depth = 0
    while true
        # hmotnost a vážená poloha se přičítají všem uzlům po cestě
        t.mass[node] += m
        t.com[node] += m * p
        fc = t.first_child[node]
        if fc != 0
            node = fc + child_offset(t.center[node], p)
            depth += 1
        elseif t.first_body[node] == 0
            t.first_body[node] = i
            return
        elseif depth >= MAX_DEPTH
            t.next_body[i] = t.first_body[node]
            t.first_body[node] = i
            return
        else
            # obsazený list: rozdělit a dosavadní těleso přesunout do dítěte
            j = t.first_body[node]
            t.first_body[node] = 0
            subdivide!(t, node)
            fc = t.first_child[node]
            c = fc + child_offset(t.center[node], pos[j])
            t.mass[c] += mass[j]
            t.com[c] += mass[j] * pos[j]
            t.first_body[c] = j
            node = fc + child_offset(t.center[node], p)
            depth += 1
        end
    end
end

"""
    build_tree(pos, mass) -> Tree

Postaví strom Barnes–Hut nad tělesy. Kořen je nejmenší krychle obsahující všechna tělesa.
"""
function build_tree(pos::Vector{Vec{D}}, mass::Vector{Float64}) where {D}
    n = length(pos)
    t = Tree{D}(Vec{D}[], Float64[], Float64[], Vec{D}[], Int[], Int[], zeros(Int, n))
    if n == 0
        push_node!(t, zero(Vec{D}), 1.0)
        return t
    end
    lo = reduce((a, b) -> min.(a, b), pos)
    hi = reduce((a, b) -> max.(a, b), pos)
    half = maximum(hi - lo) / 2
    push_node!(t, (lo + hi) / 2, half > 0 ? half : 1.0)
    for i in 1:n
        insert_body!(t, pos, mass, i)
    end
    @inbounds for k in eachindex(t.mass)
        if t.mass[k] > 0
            t.com[k] /= t.mass[k]
        end
    end
    return t
end

@inline function inside(t::Tree, node::Int, p)
    return maximum(abs.(p - t.center[node])) <= t.half[node]
end

# Zrychlení (bez G) na těleso i v poloze p od podstromu s kořenem `node`.
function accel_from(
    t::Tree{D},
    node::Int,
    i::Int,
    p::Vec{D},
    pos::Vector{Vec{D}},
    mass::Vector{Float64},
    θ2::Float64,
    eps2::Float64,
) where {D}
    a = zero(Vec{D})
    @inbounds begin
        t.mass[node] == 0 && return a
        fc = t.first_child[node]
        if fc == 0
            # list: přesně, těleso po tělese
            j = t.first_body[node]
            while j != 0
                if j != i
                    d = pos[j] - p
                    r2 = dot(d, d) + eps2
                    a += (mass[j] / (r2 * sqrt(r2))) * d
                end
                j = t.next_body[j]
            end
            return a
        end
        d = t.com[node] - p
        r2 = dot(d, d)
        s = 2 * t.half[node]
        # s/r < θ (bez odmocniny); buňku, ve které těleso samo leží, vždy otevřít
        if s * s < θ2 * r2 && !inside(t, node, p)
            r2e = r2 + eps2
            return (t.mass[node] / (r2e * sqrt(r2e))) * d
        end
        for k in 0:(2^D-1)
            a += accel_from(t, fc + k, i, p, pos, mass, θ2, eps2)
        end
    end
    return a
end

function accelerations!(
    acc::Vector{Vec{D}},
    pos::Vector{Vec{D}},
    mass::Vector{Float64},
    G::Float64,
    softening::Float64,
    model::BarnesHut,
) where {D}
    n = length(pos)
    n == 0 && return acc
    tree = build_tree(pos, mass)
    θ2 = model.θ^2
    eps2 = softening^2
    Threads.@threads for i in 1:n
        @inbounds acc[i] = G * accel_from(tree, 1, i, pos[i], pos, mass, θ2, eps2)
    end
    return acc
end
