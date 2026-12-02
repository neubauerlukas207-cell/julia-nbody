@testset "System a diagnostika" begin
    @testset "konstruktor kontroluje vstup" begin
        p = [SVector(0.0, 0.0), SVector(1.0, 0.0)]
        v = [SVector(0.0, 0.0), SVector(0.0, 1.0)]
        sys = System(p, v, [1.0, 2.0])
        @test nbodies(sys) == 2
        @test dimension(sys) == 2
        @test sys.t == 0.0
        @test_throws DimensionMismatch System(p, v[1:1], [1.0, 2.0])
        @test_throws DimensionMismatch System(p, v, [1.0])
        @test_throws ArgumentError System(p, v, [1.0, -2.0])
        @test_throws ArgumentError System(p, v, [1.0, Inf])
        @test_throws ArgumentError System(p, v, [1.0, 2.0]; softening = -1)
        @test_throws ArgumentError System(p, v, [1.0, 2.0]; G = 0)

        # z matic D × N (sloupec = těleso), celočíselné vstupy se převedou
        m = System([0 1 2; 0 0 5], [0 0 0; 1 1 1], [1, 1, 1]; G = 2)
        @test dimension(m) == 2
        @test m.pos[3] == SVector(2.0, 5.0)
        @test m.vel[1] == SVector(0.0, 1.0)
        @test m.G === 2.0
    end

    @testset "copy je nezávislá" begin
        sys = kepler_two_body()
        c = copy(sys)
        c.pos[1] = SVector(9.0, 9.0)
        c.t = 5.0
        @test sys.pos[1] != c.pos[1]
        @test sys.t == 0.0
    end

    # těleso 1: m = 1 v počátku, těleso 2: m = 4 v (2, 0, 0) s rychlostí (0, 3, 0), G = 2
    two() = System(
        [SVector(0.0, 0.0, 0.0), SVector(2.0, 0.0, 0.0)],
        [SVector(0.0, 0.0, 0.0), SVector(0.0, 3.0, 0.0)],
        [1.0, 4.0];
        G = 2.0,
    )

    @testset "energie, hybnost, moment hybnosti a těžiště dvou těles" begin
        sys = two()
        @test potential_energy(sys) ≈ -2.0 * 1.0 * 4.0 / 2.0
        @test kinetic_energy(sys) ≈ 0.5 * 4.0 * 9.0
        @test total_energy(sys) ≈ 18.0 - 4.0
        @test momentum(sys) ≈ SVector(0.0, 12.0, 0.0)
        @test angular_momentum(sys) ≈ SVector(0.0, 0.0, 24.0)
        R, V = center_of_mass(sys)
        @test R ≈ SVector(1.6, 0.0, 0.0)
        @test V ≈ SVector(0.0, 2.4, 0.0)

        sys.softening = 1.5
        @test potential_energy(sys) ≈ -2.0 * 4.0 / sqrt(4.0 + 1.5^2)
    end

    @testset "přímý součet: Newtonův zákon a akce = reakce" begin
        acc = accelerations(two())
        @test acc[1] ≈ SVector(2.0, 0.0, 0.0)    # G m₂ / r² = 2·4/4
        @test acc[2] ≈ SVector(-0.5, 0.0, 0.0)   # G m₁ / r² = 2·1/4
        @test 1.0 * acc[1] + 4.0 * acc[2] ≈ zero(SVector{3,Float64}) atol = 1e-15
    end

    @testset "síla je záporný gradient potenciální energie" begin
        rng = Xoshiro(3)
        n = 12
        sys = System(
            [SVector{3}(randn(rng, 3)) for _ in 1:n],
            [zero(SVector{3,Float64}) for _ in 1:n],
            0.5 .+ rand(rng, n);
            G = 1.3,
            softening = 0.1,
        )
        acc = accelerations(sys)
        h = 1e-6
        for k in (1, 5, n), d in 1:3
            e = SVector{3}(ntuple(i -> i == d ? h : 0.0, 3))
            base = sys.pos[k]
            sys.pos[k] = base + e
            Uplus = potential_energy(sys)
            sys.pos[k] = base - e
            Uminus = potential_energy(sys)
            sys.pos[k] = base
            force = -(Uplus - Uminus) / (2h)
            @test sys.mass[k] * acc[k][d] ≈ force rtol = 1e-6 atol = 1e-8
        end
    end

    @testset "moment hybnosti ve 2D je skalár" begin
        sys = kepler_two_body(; e = 0.0, m1 = 1.0, m2 = 1.0)
        L = angular_momentum(sys)
        @test L isa Float64
        @test L > 0   # obíhá proti směru hodinových ručiček
    end
end
