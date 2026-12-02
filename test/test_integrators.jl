relpos(sys) = sys.pos[2] - sys.pos[1]

@testset "Integrátory" begin
    @testset "Keplerova dráha se po jednom oběhu vrátí do výchozího bodu" begin
        for e in (0.0, 0.5), (integrator, tol) in ((VelocityVerlet(), 1e-3), (RK4(), 1e-6))
            sys = kepler_two_body(; e, m1 = 1.0, m2 = 0.1)
            T = kepler_period(1.0, 1.1)
            start = copy(sys.pos)
            r0 = relpos(sys)
            n = 4000
            sim = Simulation(sys, integrator)

            # po půl oběhu je těleso na druhé straně dráhy (test není triviální)
            run!(sim, T / n, n ÷ 2)
            @test norm(relpos(sys) - r0) > 1.0

            run!(sim, T / n, n ÷ 2)
            @test sys.t ≈ T
            @test norm(relpos(sys) - r0) / norm(r0) < tol
            @test maximum(norm.(sys.pos .- start)) < tol
        end

        # Euler se při stejném kroku nevrátí ani zdaleka tak přesně
        sys = kepler_two_body(; e = 0.5, m1 = 1.0, m2 = 0.1)
        T = kepler_period(1.0, 1.1)
        r0 = relpos(sys)
        run!(Simulation(sys, Euler()), T / 2000, 2000)
        @test norm(relpos(sys) - r0) / norm(r0) > 1e-2
    end

    @testset "Verlet drží energii lépe než Euler" begin
        T = kepler_period(1.0, 1.001)
        per_orbit = 2000
        orbits = 10
        results = Dict(
            name => run!(
                Simulation(kepler_two_body(; e = 0.6), integrator),
                T / per_orbit,
                orbits * per_orbit;
                save_every = 1,
            ) for (name, integrator) in (:euler => Euler(), :verlet => VelocityVerlet())
        )
        verlet, euler = results[:verlet], results[:euler]
        @test verlet.max_energy_error < 2e-3
        @test euler.max_energy_error > 50 * verlet.max_energy_error

        # Verlet: chyba energie osciluje, ale neroste (symplektická metoda)
        relerr(r) = abs.((r.energy .- r.energy[1]) ./ r.energy[1])
        half = length(verlet.energy) ÷ 2
        ev = relerr(verlet)
        @test maximum(ev[(half+1):end]) < 1.5 * maximum(ev[1:half])
        # Euler: chyba systematicky narůstá
        ee = relerr(euler)
        @test ee[end] > 1.2 * ee[half]
    end

    @testset "řád konvergence: Euler 1, Verlet 2, RK4 4" begin
        function error_after_orbit(integrator, n)
            sys = kepler_two_body(; e = 0.0)
            start = copy(sys.pos)
            run!(Simulation(sys, integrator), kepler_period(1.0, 1.001) / n, n)
            return maximum(norm.(sys.pos .- start))
        end
        for (integrator, p, n) in ((Euler(), 1, 4000), (VelocityVerlet(), 2, 400), (RK4(), 4, 200))
            e1 = error_after_orbit(integrator, n)
            e2 = error_after_orbit(integrator, 2n)
            @test log2(e1 / e2) ≈ p atol = 0.25
        end
    end

    @testset "Verlet zachovává moment hybnosti přesně, Euler ne" begin
        T = kepler_period(1.0, 1.001)
        res_verlet = run!(Simulation(kepler_two_body(; e = 0.6), VelocityVerlet()), T / 500, 5000)
        L = res_verlet.angular_momentum
        @test maximum(abs.(L .- L[1])) / abs(L[1]) < 1e-11

        res_euler = run!(Simulation(kepler_two_body(; e = 0.6), Euler()), T / 500, 5000)
        L = res_euler.angular_momentum
        @test abs(L[end] - L[1]) / abs(L[1]) > 1e-4
    end

    @testset "hybnost se zachovává pro všechny integrátory" begin
        for integrator in (Euler(), VelocityVerlet(), RK4())
            sys = plummer_sphere(64; rng = Xoshiro(11), softening = 0.05)
            res = run!(Simulation(sys, integrator), 0.005, 300; save_every = 50)
            @test res.max_momentum_drift < 1e-12
        end
    end

    @testset "těžiště se pohybuje rovnoměrně přímočaře" begin
        sys = plummer_sphere(50; rng = Xoshiro(5), softening = 0.05, velocity = (0.3, -0.2, 0.1))
        R0, V0 = center_of_mass(sys)
        @test V0 ≈ SVector(0.3, -0.2, 0.1)
        run!(Simulation(sys, VelocityVerlet()), 0.01, 200)
        R, V = center_of_mass(sys)
        @test R ≈ R0 + V0 * sys.t atol = 1e-10
        @test V ≈ V0 atol = 1e-12
    end

    @testset "osmička tří těles se po periodě vrátí" begin
        sys = figure_eight()
        start = copy(sys.pos)
        T = figure_eight_period()
        res = run!(Simulation(sys, RK4()), T / 4000, 4000; save_every = 400)
        @test maximum(norm.(sys.pos .- start)) < 1e-4
        @test res.max_energy_error < 1e-7
        @test norm(center_of_mass(sys)[1]) < 1e-12
    end

    @testset "run! ukládá průběh" begin
        sim = Simulation(kepler_two_body())
        res = run!(sim, 0.01, 10; save_every = 3, save_positions = true)
        @test res.t ≈ [0.0, 0.03, 0.06, 0.09, 0.10]
        @test length(res.energy) == length(res.positions) == 5
        @test res.positions[1] != res.positions[end]
        @test run!(Simulation(kepler_two_body()), 0.01, 0).t == [0.0]
        @test_throws ArgumentError run!(sim, 0.01, -1)
    end

    @testset "Verlet znovu použije zrychlení z minulého kroku" begin
        # dva kroky po dt musí dát totéž co ruční výpočet bez cache
        a = kepler_two_body(; e = 0.3)
        b = copy(a)
        sa = Simulation(a, VelocityVerlet())
        step!(sa, 0.01)
        step!(sa, 0.01)
        for _ in 1:2
            step!(Simulation(b, VelocityVerlet()), 0.01)   # nová simulace = vždy čerstvé síly
        end
        @test a.pos == b.pos
        @test a.vel == b.vel
    end
end
