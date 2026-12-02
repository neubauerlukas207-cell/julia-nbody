function random_system(D, n; rng, softening = 0.0)
    return System(
        [SVector{D}(randn(rng, D)) for _ in 1:n],
        [zero(SVector{D,Float64}) for _ in 1:n],
        0.1 .+ rand(rng, n);
        softening,
    )
end

relative_errors(approx, exact) = [norm(a - e) / norm(e) for (a, e) in zip(approx, exact)]
median_of(x) = sort(x)[(length(x)+1)÷2]

@testset "Barnes–Hut" begin
    @testset "strom: hmotnosti, těžiště a listy (leaf_size = $leaf)" for leaf in (1, 8)
        sys = plummer_sphere(500; rng = Xoshiro(1))
        tree = build_tree(sys.pos, sys.mass; leaf_size = leaf)
        @test tree.mass[1] ≈ sum(sys.mass)
        @test tree.count[1] == nbodies(sys)
        @test tree.com[1] ≈ center_of_mass(sys)[1] atol = 1e-12

        seen = Int[]
        for k in 1:length(tree)
            fc = tree.first_child[k]
            if fc == 0
                j = tree.first_body[k]
                in_leaf = 0
                while j != 0
                    push!(seen, j)
                    in_leaf += 1
                    # těleso leží uvnitř buňky svého listu
                    @test maximum(abs.(sys.pos[j] - tree.center[k])) <= tree.half[k] * (1 + 1e-12)
                    j = tree.next_body[j]
                end
                @test in_leaf == tree.count[k] <= leaf
            else
                children = fc:(fc+7)
                @test sum(tree.mass[children]) ≈ tree.mass[k]
                @test sum(tree.count[children]) == tree.count[k]
                @test all(tree.half[children] .≈ tree.half[k] / 2)
            end
        end
        @test sort(seen) == 1:nbodies(sys)   # každé těleso právě jednou
    end

    @testset "θ = 0 odpovídá přímému součtu" begin
        for D in (2, 3), ε in (0.0, 0.01), leaf in (1, 8)
            sys = random_system(D, 400; rng = Xoshiro(10D), softening = ε)
            exact = accelerations(sys, DirectSum())
            bh = accelerations(sys, BarnesHut(0.0; leaf_size = leaf))
            @test maximum(norm.(bh .- exact)) <= 1e-12 * maximum(norm.(exact))
            @test maximum(relative_errors(bh, exact)) < 1e-9
        end
    end

    @testset "chyba roste s θ a pro běžné θ je malá" begin
        sys = plummer_sphere(2000; rng = Xoshiro(2), softening = 0.01)
        exact = accelerations(sys, DirectSum())
        errs = [
            median_of(relative_errors(accelerations(sys, BarnesHut(θ)), exact)) for
            θ in (0.2, 0.5, 0.8, 1.2)
        ]
        @test issorted(errs)
        @test errs[1] < 2e-3
        @test errs[2] < 1e-2
        @test errs[3] < 5e-2
    end

    @testset "tělesa ve stejném bodě nezacyklí stavbu stromu" begin
        p = [SVector(0.5, 0.5, 0.5) for _ in 1:5]
        append!(p, [SVector(1.0, 0.0, 0.0), SVector(-1.0, 2.0, 0.0)])
        sys = System(p, zero.(p), ones(length(p)); softening = 0.1)
        tree = build_tree(sys.pos, sys.mass)
        @test tree.mass[1] ≈ 7.0
        exact = accelerations(sys, DirectSum())
        @test accelerations(sys, BarnesHut(0.0)) ≈ exact
        @test all(a -> all(isfinite, a), accelerations(sys, BarnesHut(0.7)))
    end

    @testset "okrajové případy" begin
        single = System([SVector(1.0, 2.0)], [SVector(0.0, 0.0)], [3.0])
        @test accelerations(single, BarnesHut()) == [SVector(0.0, 0.0)]
        none = System(SVector{3,Float64}[], SVector{3,Float64}[], Float64[])
        @test accelerations(none, BarnesHut()) == SVector{3,Float64}[]
        @test length(build_tree(none.pos, none.mass)) == 1
        @test_throws ArgumentError BarnesHut(-0.1)
        @test_throws ArgumentError BarnesHut(0.5; leaf_size = 0)
    end

    @testset "buňka, ve které těleso leží, se neaproximuje ani při velkém θ" begin
        # Bez této kontroly by kořen (s/r = 2 < θ) působil na těleso 1 i jeho vlastní hmotností.
        p = [SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0)]
        sys = System(p, zero.(p), [1.0, 1.0])
        exact = accelerations(sys, DirectSum())
        @test accelerations(sys, BarnesHut(10.0; leaf_size = 1)) ≈ exact
    end

    @testset "vlákna nemění výsledek" begin
        sys = plummer_sphere(1000; rng = Xoshiro(9), softening = 0.01)
        @test accelerations(sys, BarnesHut(0.6; threaded = false)) ==
              accelerations(sys, BarnesHut(0.6; threaded = true))
    end

    @testset "simulace se stromem drží energii" begin
        sys = plummer_sphere(300; rng = Xoshiro(4), softening = 0.05)
        res = run!(Simulation(sys, VelocityVerlet(), BarnesHut(0.5)), 0.005, 200; save_every = 20)
        @test res.max_energy_error < 1e-2
        @test res.max_momentum_drift < 1e-2   # strom třetí Newtonův zákon nezaručuje
    end
end
