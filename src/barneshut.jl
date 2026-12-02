"""
    BarnesHut(θ = 0.5; leaf_size = 8, threaded = true)

Aproximace sil stromem (quadtree ve 2D, octree ve 3D), O(N log N).

Prostor se rekurzivně dělí na 2ᴰ podbuněk, dokud v každém listu není nejvýš
`leaf_size` těles. Každá buňka zná svou hmotnost a těžiště. Při výpočtu síly na
těleso se vzdálená buňka (velikost `s`, vzdálenost těžiště `r`, `s/r < θ`) nahradí
jedním bodem v jejím těžišti; jinak se otevře a projdou se její děti, v listu
tělesa jedno po druhém. Buňka, ve které těleso samo leží, se nikdy neaproximuje.

`θ = 0` nepřijme žádnou aproximaci, výsledek je pak přesný přímý součet.
S `threaded = true` se síly na jednotlivá tělesa počítají ve více vláknech.
"""
struct BarnesHut <: ForceModel
    θ::Float64
    leaf_size::Int
    threaded::Bool
    function BarnesHut(θ::Real = 0.5; leaf_size::Integer = 8, threaded::Bool = true)
        θ >= 0 || throw(ArgumentError("θ nesmí být záporné"))
        leaf_size >= 1 || throw(ArgumentError("leaf_size musí být alespoň 1"))
        return new(Float64(θ), Int(leaf_size), threaded)
    end
end

# Hloubka, pod kterou se buňky už nedělí (tělesa ve stejném bodě skončí ve společném listu).
const MAX_DEPTH = 64

"""
    Tree{D}

Strom Barnes–Hut uložený po sloupcích: uzel `k` má střed `center[k]`, poloviční
hranu `half[k]`, hmotnost `mass[k]`, těžiště `com[k]` a počet těles `count[k]`.
Děti vnitřního uzlu jsou uložené za sebou od indexu `first_child[k]`, list má
`first_child[k] == 0` a jeho tělesa tvoří řetězec `first_body[k] → next_body[…] → … → 0`.
"""
struct Tree{D}
    center::Vector{Vec{D}}
    half::Vector{Float64}
    mass::Vector{Float64}
    com::Vector{Vec{D}}
    count::Vector{Int}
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
    push!(t.count, 0)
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

@inline function add_to_node!(t::Tree, node::Int, p, m)
    t.mass[node] += m
    t.com[node] += m * p
    t.count[node] += 1
    return nothing
end

function insert_body!(t::Tree, pos, mass, i::Int, leaf_size::Int)
    p = pos[i]
    m = mass[i]
    node = 1
    depth = 0
    while true
        # hmotnost, vážená poloha a počet se přičítají všem uzlům po cestě
        add_to_node!(t, node, p, m)
        fc = t.first_child[node]
        if fc != 0
            node = fc + child_offset(t.center[node], p)
            depth += 1
        elseif t.count[node] <= leaf_size || depth >= MAX_DEPTH
            t.next_body[i] = t.first_body[node]
            t.first_body[node] = i
            return
        else
            # plný list: rozdělit a dosavadní tělesa rozdat dětem
            subdivide!(t, node)
            fc = t.first_child[node]
            j = t.first_body[node]
            t.first_body[node] = 0
            while j != 0
                following = t.next_body[j]
                c = fc + child_offset(t.center[node], pos[j])
                add_to_node!(t, c, pos[j], mass[j])
                t.next_body[j] = t.first_body[c]
                t.first_body[c] = j
                j = following
            end
            node = fc + child_offset(t.center[node], p)
            depth += 1
        end
    end
end

"""
    build_tree(pos, mass; leaf_size = 8) -> Tree

Postaví strom Barnes–Hut nad tělesy. Kořen je nejmenší krychle obsahující všechna
tělesa, list obsahuje nejvýš `leaf_size` těles (kromě těles ve stejném bodě).
"""
function build_tree(pos::Vector{Vec{D}}, mass::Vector{Float64}; leaf_size::Integer = 8) where {D}
    n = length(pos)
    t = Tree{D}(Vec{D}[], Float64[], Float64[], Vec{D}[], Int[], Int[], Int[], zeros(Int, n))
    if n == 0
        push_node!(t, zero(Vec{D}), 1.0)
        return t
    end
    lo = reduce((a, b) -> min.(a, b), pos)
    hi = reduce((a, b) -> max.(a, b), pos)
    half = maximum(hi - lo) / 2
    push_node!(t, (lo + hi) / 2, half > 0 ? half : 1.0)
    for i in 1:n
        insert_body!(t, pos, mass, i, Int(leaf_size))
    end
    @inbounds for k in eachindex(t.mass)
        if t.mass[k] > 0
            t.com[k] /= t.mass[k]
        end
    end
    return t
end

# Kompaktní podoba stromu pro průchod: buňky v pořadí do šířky, každá s rozsahem
# neprázdných dětí, a tělesa listů uložená souvisle (lepší práce s cache).
struct Cell{D}
    com::Vec{D}
    center::Vec{D}
    mass::Float64
    half::Float64
    first::Int   # první dítě v poli buněk, 0 = list
    nchild::Int  # počet neprázdných dětí
    body_start::Int
    body_count::Int
end

struct FlatTree{D}
    cells::Vector{Cell{D}}
    body::Vector{Int}       # index tělesa
    pos::Vector{Vec{D}}     # kopie poloh v pořadí listů
    mass::Vector{Float64}
end

function flatten(t::Tree{D}, pos::Vector{Vec{D}}, mass::Vector{Float64}) where {D}
    queue = [1]  # uzly stromu v pořadí buněk
    cells = Cell{D}[]
    body = Int[]
    head = 1
    while head <= length(queue)
        k = queue[head]
        fc = t.first_child[k]
        if fc == 0
            start = length(body) + 1
            j = t.first_body[k]
            while j != 0
                push!(body, j)
                j = t.next_body[j]
            end
            push!(
                cells,
                Cell{D}(t.com[k], t.center[k], t.mass[k], t.half[k], 0, 0, start, t.count[k]),
            )
        else
            first = length(queue) + 1
            for c in fc:(fc+2^D-1)
                t.count[c] > 0 && push!(queue, c)
            end
            nchild = length(queue) - first + 1
            push!(cells, Cell{D}(t.com[k], t.center[k], t.mass[k], t.half[k], first, nchild, 0, 0))
        end
        head += 1
    end
    return FlatTree{D}(cells, body, pos[body], mass[body])
end

@inline inside(c::Cell, p) = maximum(abs.(p - c.center)) <= c.half

# Zrychlení (bez G) na těleso i v poloze p; `stack` je pracovní pole pro průchod.
function accel_on(
    ft::FlatTree{D},
    i::Int,
    p::Vec{D},
    θ2::Float64,
    eps2::Float64,
    stack::Vector{Int},
) where {D}
    a = zero(Vec{D})
    top = 1
    @inbounds stack[1] = 1
    @inbounds while top > 0
        c = ft.cells[stack[top]]
        top -= 1
        d = c.com - p
        r2 = dot(d, d)
        s = 2 * c.half
        if s * s < θ2 * r2 && !inside(c, p)
            # s/r < θ: celá buňka jako jeden bod v těžišti (buňku s tělesem i nikdy)
            r2e = r2 + eps2
            a += (c.mass / (r2e * sqrt(r2e))) * d
        elseif c.first == 0
            # list: přesně, těleso po tělese
            for q in c.body_start:(c.body_start+c.body_count-1)
                ft.body[q] == i && continue
                dq = ft.pos[q] - p
                rq2 = dot(dq, dq) + eps2
                a += (ft.mass[q] / (rq2 * sqrt(rq2))) * dq
            end
        else
            for q in c.first:(c.first+c.nchild-1)
                top += 1
                stack[top] = q
            end
        end
    end
    return a
end

stack_size(D) = (MAX_DEPTH + 2) * 2^D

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
    ft = flatten(build_tree(pos, mass; leaf_size = model.leaf_size), pos, mass)
    θ2 = model.θ^2
    eps2 = softening^2
    if model.threaded && Threads.nthreads() > 1
        chunk = cld(n, 4 * Threads.nthreads())
        @sync for lo in 1:chunk:n
            Threads.@spawn begin
                # vlastní pracovní pole pro každou úlohu (`local`, aby se nesdílelo přes closure)
                local task_stack = Vector{Int}(undef, stack_size(D))
                @inbounds for i in lo:min(lo + chunk - 1, n)
                    acc[i] = G * accel_on(ft, i, pos[i], θ2, eps2, task_stack)
                end
            end
        end
    else
        stack = Vector{Int}(undef, stack_size(D))
        @inbounds for i in 1:n
            acc[i] = G * accel_on(ft, i, pos[i], θ2, eps2, stack)
        end
    end
    return acc
end
