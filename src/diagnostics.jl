"""
    kinetic_energy(sys)

Kinetická energie `Σ ½ mᵢ |vᵢ|²`.
"""
function kinetic_energy(sys::System)
    T = 0.0
    @inbounds for i in eachindex(sys.mass)
        T += sys.mass[i] * dot(sys.vel[i], sys.vel[i])
    end
    return T / 2
end

"""
    potential_energy(sys)

Potenciální energie `-G Σ_{i<j} mᵢ mⱼ / √(|rᵢ - rⱼ|² + ε²)`. Odpovídá změkčené síle,
kterou počítá [`DirectSum`](@ref), takže součet s kinetickou energií je zachovávaná veličina.
Počítá se vždy přímo, O(N²).
"""
function potential_energy(sys::System)
    pos, m = sys.pos, sys.mass
    eps2 = sys.softening^2
    U = 0.0
    @inbounds for i in 1:(length(pos)-1)
        Ui = 0.0
        for j in (i+1):length(pos)
            d = pos[j] - pos[i]
            Ui += m[j] / sqrt(dot(d, d) + eps2)
        end
        U += m[i] * Ui
    end
    return -sys.G * U
end

"""
    total_energy(sys)

Celková mechanická energie (kinetická + potenciální).
"""
total_energy(sys::System) = kinetic_energy(sys) + potential_energy(sys)

"""
    momentum(sys)

Celková hybnost `Σ mᵢ vᵢ`.
"""
function momentum(sys::System{D}) where {D}
    P = zero(Vec{D})
    @inbounds for i in eachindex(sys.mass)
        P += sys.mass[i] * sys.vel[i]
    end
    return P
end

"""
    angular_momentum(sys)

Celkový moment hybnosti vůči počátku `Σ mᵢ rᵢ × vᵢ`. Ve 3D vektor, ve 2D skalár (složka z).
"""
function angular_momentum(sys::System{3})
    L = zero(Vec{3})
    @inbounds for i in eachindex(sys.mass)
        L += sys.mass[i] * cross(sys.pos[i], sys.vel[i])
    end
    return L
end

function angular_momentum(sys::System{2})
    L = 0.0
    @inbounds for i in eachindex(sys.mass)
        r, v = sys.pos[i], sys.vel[i]
        L += sys.mass[i] * (r[1] * v[2] - r[2] * v[1])
    end
    return L
end

# V jiných dimenzích moment hybnosti jako vektor nedefinujeme.
angular_momentum(::System) = NaN

"""
    center_of_mass(sys) -> (poloha, rychlost)

Poloha a rychlost těžiště.
"""
function center_of_mass(sys::System{D}) where {D}
    M = sum(sys.mass)
    R = zero(Vec{D})
    @inbounds for i in eachindex(sys.mass)
        R += sys.mass[i] * sys.pos[i]
    end
    return R / M, momentum(sys) / M
end
