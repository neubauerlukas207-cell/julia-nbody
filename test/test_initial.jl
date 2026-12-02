@testset "Počáteční podmínky" begin
    @testset "Keplerova dráha: energie a moment hybnosti odpovídají teorii" begin
        a, e, m1, m2, G = 1.7, 0.3, 2.0, 0.5, 1.5
        sys = kepler_two_body(; a, e, m1, m2, G)
        M = m1 + m2
        μ = m1 * m2 / M
        @test total_energy(sys) ≈ -G * m1 * m2 / (2a)
        @test angular_momentum(sys) ≈ μ * sqrt(G * M * a * (1 - e^2))
        @test norm(relpos(sys)) ≈ a * (1 - e)          # start v pericentru
        @test norm(momentum(sys)) < 1e-14
        @test norm(center_of_mass(sys)[1]) < 1e-14
        @test kepler_period(a, M; G) ≈ 2π * sqrt(a^3 / (G * M))
        @test_throws ArgumentError kepler_two_body(; e = 1.0)
        @test_throws ArgumentError kepler_two_body(; a = -1.0)
    end

    @testset "osmička: nulová hybnost i těžiště" begin
        sys = figure_eight()
        @test nbodies(sys) == 3
        @test norm(momentum(sys)) < 1e-12
        @test norm(center_of_mass(sys)[1]) < 1e-12
        @test total_energy(sys) < 0
    end

    @testset "Plummerova koule je ve viriálové rovnováze" begin
        n = 3000
        sys = plummer_sphere(n; rng = Xoshiro(42))
        @test nbodies(sys) == n
        @test sum(sys.mass) ≈ 1.0
        @test norm(center_of_mass(sys)[1]) < 1e-12
        @test norm(momentum(sys)) < 1e-12
        K, W = kinetic_energy(sys), potential_energy(sys)
        @test 2K / abs(W) ≈ 1.0 atol = 0.1           # viriálová věta: 2K + W = 0
        @test K + W ≈ -3π / 64 rtol = 0.15            # teoretická energie Plummerova modelu

        # škálování: dvojnásobná hmotnost a poloměr, posun těžiště
        big = plummer_sphere(
            500;
            rng = Xoshiro(1),
            total_mass = 2.0,
            scale = 2.0,
            center = (10.0, 0.0, 0.0),
            velocity = (0.0, 1.0, 0.0),
        )
        R, V = center_of_mass(big)
        @test R ≈ SVector(10.0, 0.0, 0.0)
        @test V ≈ SVector(0.0, 1.0, 0.0)
        @test sum(big.mass) ≈ 2.0
        @test_throws ArgumentError plummer_sphere(0)
    end

    @testset "disková galaxie: kruhové dráhy v nakloněné rovině" begin
        n = 400
        gal = disk_galaxy(
            n;
            rng = Xoshiro(7),
            central_mass = 1.0,
            disk_mass = 0.2,
            radius = 2.0,
            inner_radius = 0.5,
            thickness = 0.0,
        )
        @test nbodies(gal) == n + 1
        @test gal.mass[1] == 1.0
        @test sum(gal.mass) ≈ 1.2
        r = [norm(p) for p in gal.pos[2:end]]
        @test all(0.5 .<= r .<= 2.0)
        @test all(p -> p[3] == 0, gal.pos)
        # rychlost kolmá na průvodič a velikost √(G M(<r) / r)
        for i in 2:5:(n+1)
            p, v = gal.pos[i], gal.vel[i]
            ri = norm(p)
            enclosed = 1.0 + 0.2 * (ri^2 - 0.25) / (4.0 - 0.25)
            @test abs(p' * v) < 1e-12
            @test norm(v) ≈ sqrt(enclosed / ri)
        end
        L = angular_momentum(gal)
        @test L[3] > 0 && abs(L[1]) < 1e-12 && abs(L[2]) < 1e-12

        tilted = disk_galaxy(n; rng = Xoshiro(7), inclination = π / 2, thickness = 0.0)
        Lt = angular_momentum(tilted)
        @test Lt[2] < 0 && abs(Lt[3]) < 1e-10 * norm(Lt)   # rotace kolem osy x o 90°
        @test_throws ArgumentError disk_galaxy(10; inner_radius = 2.0, radius = 1.0)
    end

    @testset "spojení soustav" begin
        a = plummer_sphere(10; rng = Xoshiro(1), softening = 0.01)
        b = plummer_sphere(20; rng = Xoshiro(2), softening = 0.05)
        m = merge_systems(a, b)
        @test nbodies(m) == 30
        @test m.softening == 0.05
        @test m.pos[11] == b.pos[1]
        @test_throws ArgumentError merge_systems(a, plummer_sphere(5; G = 2.0))
    end
end
