"""
    kepler_period(a, M; G = 1.0)

Oběžná doba dvou těles s velkou poloosou `a` a celkovou hmotností `M` (3. Keplerův zákon).
"""
kepler_period(a::Real, M::Real; G::Real = 1.0) = 2π * sqrt(a^3 / (G * M))

"""
    kepler_two_body(; a = 1.0, e = 0.0, m1 = 1.0, m2 = 1e-3, G = 1.0) -> System{2}

Dvě tělesa na eliptické dráze s velkou poloosou `a` a výstředností `e`, startují
v pericentru. Soustava je v klidové soustavě těžiště (těžiště v počátku, nulová hybnost).
"""
function kepler_two_body(;
    a::Real = 1.0,
    e::Real = 0.0,
    m1::Real = 1.0,
    m2::Real = 1e-3,
    G::Real = 1.0,
)
    0 <= e < 1 || throw(ArgumentError("výstřednost musí být v intervalu [0, 1)"))
    a > 0 || throw(ArgumentError("velká poloosa musí být kladná"))
    M = m1 + m2
    rp = a * (1 - e)                   # vzdálenost v pericentru
    vp = sqrt(G * M * (1 + e) / rp)    # relativní rychlost v pericentru (vis-viva)
    pos = [Vec{2}(-m2 / M * rp, 0), Vec{2}(m1 / M * rp, 0)]
    vel = [Vec{2}(0, -m2 / M * vp), Vec{2}(0, m1 / M * vp)]
    return System(pos, vel, [m1, m2]; G)
end

"""
    figure_eight() -> System{2}

Periodické řešení problému tří těles stejné hmotnosti, které obíhají po jedné
křivce tvaru osmičky (Chenciner a Montgomery, 2000). Perioda viz
[`figure_eight_period`](@ref).
"""
function figure_eight()
    x1 = Vec{2}(0.97000436, -0.24308753)
    v3 = Vec{2}(-0.93240737, -0.86473146)
    pos = [x1, -x1, zero(Vec{2})]
    vel = [-v3 / 2, -v3 / 2, v3]
    return System(pos, vel, ones(3))
end

"""
    figure_eight_period()

Perioda osmičkové dráhy z [`figure_eight`](@ref) (pro G = m = 1).
"""
figure_eight_period() = 6.32591398

function random_direction(rng::AbstractRNG)
    z = 2 * rand(rng) - 1
    φ = 2π * rand(rng)
    s = sqrt(1 - z^2)
    return Vec{3}(s * cos(φ), s * sin(φ), z)
end

"""
    plummer_sphere(n; rng, total_mass = 1.0, scale = 1.0, G = 1.0, softening = 0.0,
                   center = 0, velocity = 0) -> System{3}

Hvězdokupa podle Plummerova modelu ve viriálové rovnováze (metoda Aarseth, Hénon
a Wielen 1974): poloměry z inverzní kumulativní hmotnosti, rychlosti zamítacím
výběrem z rozdělení `q² (1 - q²)^{7/2}`. Těžiště je v `center` a pohybuje se
rychlostí `velocity`.
"""
function plummer_sphere(
    n::Integer;
    rng::AbstractRNG = default_rng(),
    total_mass::Real = 1.0,
    scale::Real = 1.0,
    G::Real = 1.0,
    softening::Real = 0.0,
    center = zero(Vec{3}),
    velocity = zero(Vec{3}),
)
    n >= 1 || throw(ArgumentError("počet těles musí být alespoň 1"))
    pos = Vector{Vec{3}}(undef, n)
    vel = Vector{Vec{3}}(undef, n)
    for i in 1:n
        # M(r) = r³ / (1 + r²)^{3/2}; uříznout vzácný vzdálený chvost
        X = 0.999 * rand(rng)
        r = 1 / sqrt(X^(-2 / 3) - 1)
        q = 0.0
        while true
            q = rand(rng)
            0.1 * rand(rng) < q^2 * (1 - q^2)^3.5 && break
        end
        v_escape = sqrt(2.0) * (1 + r^2)^(-1 / 4)
        pos[i] = r * random_direction(rng)
        vel[i] = q * v_escape * random_direction(rng)
    end
    # přepočet z jednotek G = M = a = 1
    vscale = sqrt(G * total_mass / scale)
    pos .*= scale
    vel .*= vscale
    # posun do klidové soustavy těžiště a pak na požadované místo
    pos .-= Ref(sum(pos) / n)
    vel .-= Ref(sum(vel) / n)
    pos .+= Ref(Vec{3}(center))
    vel .+= Ref(Vec{3}(velocity))
    return System(pos, vel, fill(total_mass / n, n); G, softening)
end

"""
    disk_galaxy(n; rng, central_mass = 1.0, disk_mass = 0.2, radius = 1.0, inner_radius = 0.2,
                thickness = 0.02, inclination = 0.0, center = 0, velocity = 0, G = 1.0,
                softening = 0.05) -> System{3}

Disková galaxie: centrální hmota (jádro) a `n` hvězd s rovnoměrnou plošnou hustotou
mezi `inner_radius` a `radius` na kruhových drahách proti směru hodinových ručiček.
Kruhová rychlost počítá s jádrem i s hmotou disku uvnitř dané vzdálenosti. Disk je
nakloněný o úhel `inclination` kolem osy x.
"""
function disk_galaxy(
    n::Integer;
    rng::AbstractRNG = default_rng(),
    central_mass::Real = 1.0,
    disk_mass::Real = 0.2,
    radius::Real = 1.0,
    inner_radius::Real = 0.2,
    thickness::Real = 0.02,
    inclination::Real = 0.0,
    center = zero(Vec{3}),
    velocity = zero(Vec{3}),
    G::Real = 1.0,
    softening::Real = 0.05,
)
    n >= 1 || throw(ArgumentError("počet hvězd musí být alespoň 1"))
    0 < inner_radius < radius || throw(ArgumentError("musí platit 0 < inner_radius < radius"))
    c, s = cos(inclination), sin(inclination)
    tilt(v) = Vec{3}(v[1], c * v[2] - s * v[3], s * v[2] + c * v[3])

    pos = [zero(Vec{3})]
    vel = [zero(Vec{3})]
    r0sq, r1sq = inner_radius^2, radius^2
    for _ in 1:n
        r = sqrt(r0sq + rand(rng) * (r1sq - r0sq))
        φ = 2π * rand(rng)
        enclosed = central_mass + disk_mass * (r^2 - r0sq) / (r1sq - r0sq)
        v = sqrt(G * enclosed / r)
        push!(pos, tilt(Vec{3}(r * cos(φ), r * sin(φ), thickness * randn(rng))))
        push!(vel, tilt(Vec{3}(-v * sin(φ), v * cos(φ), 0.0)))
    end
    pos .+= Ref(Vec{3}(center))
    vel .+= Ref(Vec{3}(velocity))
    mass = [Float64(central_mass); fill(disk_mass / n, n)]
    return System(pos, vel, mass; G, softening)
end

"""
    merge_systems(a, b) -> System

Spojí dvě soustavy do jedné (např. dvě galaxie před srážkou). Musí mít stejné `G`,
změkčení se vezme větší.
"""
function merge_systems(a::System{D}, b::System{D}) where {D}
    a.G == b.G || throw(ArgumentError("soustavy musí mít stejné G"))
    return System(
        [a.pos; b.pos],
        [a.vel; b.vel],
        [a.mass; b.mass];
        G = a.G,
        softening = max(a.softening, b.softening),
        t = a.t,
    )
end
