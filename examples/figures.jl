# Vygeneruje grafy a animaci do examples/out/ a souhrn v markdownu (out/summary.md).
#
#   julia --project=examples -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
#   julia --project=examples examples/figures.jl
#
# V CI se výstupy nahrávají jako artefakt a souhrn jde do souhrnu běhu.

ENV["GKSwstype"] = "100"  # GR bez okna (headless)

using NBody
using Plots
using Printf
using Random: Xoshiro
using LinearAlgebra: norm

const OUT = joinpath(@__DIR__, "out")
mkpath(OUT)
default(; dpi = 110, framestyle = :box, titlefontsize = 11, guidefontsize = 9, legendfontsize = 8)

const INTEGRATORS = (("Euler", Euler()), ("Velocity Verlet", VelocityVerlet()), ("RK4", RK4()))
const summary_lines = String[]

# 1) Chyba energie a tvar dráhy pro tři integrátory na excentrické Keplerově dráze
function kepler_figures()
    e = 0.6
    T = kepler_period(1.0, 1.001)
    per_orbit, orbits = 400, 20
    dt = T / per_orbit

    p_energy = plot(;
        yscale = :log10,
        ylims = (1e-12, 10),
        xlabel = "čas [oběhy]",
        ylabel = "|ΔE / E₀|",
        title = "Chyba energie (e = 0.6, $per_orbit kroků na oběh)",
        legend = :bottomright,
    )
    p_orbit = plot(;
        aspect_ratio = :equal,
        xlabel = "x",
        ylabel = "y",
        title = "Dráha po $orbits obězích",
        legend = :bottomleft,
        xlims = (-3, 1.5),
        ylims = (-2, 2),
    )
    push!(summary_lines, "| integrátor | max. relativní chyba energie | návrat po 1 oběhu |")
    push!(summary_lines, "|---|---:|---:|")
    for (name, integrator) in INTEGRATORS
        sim = Simulation(kepler_two_body(; e), integrator)
        start = sim.sys.pos[2] - sim.sys.pos[1]
        res = run!(sim, dt, orbits * per_orbit; save_every = 2, save_positions = true)
        err = abs.((res.energy .- res.energy[1]) ./ res.energy[1])
        plot!(p_energy, res.t[2:end] ./ T, max.(err[2:end], 1e-16); label = name, lw = 1.5)
        rel = [p[2] - p[1] for p in res.positions]
        plot!(p_orbit, first.(rel), last.(rel); label = name, lw = 0.8)

        single = Simulation(kepler_two_body(; e), integrator)
        run!(single, dt, per_orbit)
        back = norm(single.sys.pos[2] - single.sys.pos[1] - start)
        push!(summary_lines, @sprintf("| %s | %.2e | %.2e |", name, res.max_energy_error, back))
    end
    scatter!(p_orbit, [0.0], [0.0]; label = "", color = :black, markersize = 3)
    savefig(
        plot(p_energy, p_orbit; layout = (1, 2), size = (980, 400)),
        joinpath(OUT, "kepler.png"),
    )
    return nothing
end

# 2) Osmička tří těles
function figure_eight_figure()
    sys = figure_eight()
    T = figure_eight_period()
    res = run!(Simulation(sys, RK4()), T / 2000, 2000; save_every = 4, save_positions = true)
    plt = plot(;
        aspect_ratio = :equal,
        title = "Osmička tří těles (RK4, jedna perioda)",
        legend = false,
        size = (520, 300),
    )
    for k in 1:3
        plot!(plt, [p[k][1] for p in res.positions], [p[k][2] for p in res.positions]; lw = 2)
    end
    scatter!(plt, first.(sys.pos), last.(sys.pos); color = :black, markersize = 4)
    savefig(plt, joinpath(OUT, "figure_eight.png"))
    push!(summary_lines, "")
    push!(
        summary_lines,
        @sprintf("Osmička: max. chyba energie za periodu %.1e", res.max_energy_error)
    )
    return nothing
end

median_of(x) = sort(x)[(length(x)+1)÷2]

function best_time(f; repeats = 3)
    f()  # zahřátí (kompilace)
    return minimum(@elapsed(f()) for _ in 1:repeats)
end

# 3) Barnes–Hut: přesnost podle θ a čas podle N
function barnes_hut_figure()
    sys = plummer_sphere(4000; rng = Xoshiro(1), softening = 0.01)
    exact = accelerations(sys, DirectSum())
    θs = 0.1:0.1:1.2
    errs = map(θs) do θ
        approx = accelerations(sys, BarnesHut(θ))
        median_of([norm(a - b) / norm(b) for (a, b) in zip(approx, exact)])
    end
    p_err = plot(
        θs,
        errs;
        yscale = :log10,
        marker = :circle,
        xlabel = "θ",
        ylabel = "medián relativní chyby síly",
        title = "Přesnost Barnes–Hut (N = 4000)",
        legend = false,
    )

    Ns = [250, 500, 1000, 2000, 4000, 8000, 16000, 32000]
    nt = Threads.nthreads()
    t_direct = Float64[]
    t_bh = Float64[]
    t_bh_threads = Float64[]
    for n in Ns
        s = plummer_sphere(n; rng = Xoshiro(n), softening = 0.01)
        acc = accelerations(s)
        push!(t_direct, best_time(() -> accelerations!(acc, s, DirectSum())))
        push!(t_bh, best_time(() -> accelerations!(acc, s, BarnesHut(0.5; threaded = false))))
        push!(t_bh_threads, best_time(() -> accelerations!(acc, s, BarnesHut(0.5))))
    end
    p_time = plot(
        Ns,
        [t_direct t_bh t_bh_threads] .* 1e3;
        xscale = :log10,
        yscale = :log10,
        marker = :circle,
        label = ["přímý součet O(N²)" "Barnes–Hut θ = 0.5" "Barnes–Hut, $nt vlákna"],
        xlabel = "N",
        ylabel = "čas výpočtu sil [ms]",
        title = "Škálování",
        legend = :topleft,
    )
    savefig(
        plot(p_err, p_time; layout = (1, 2), size = (980, 400)),
        joinpath(OUT, "barnes_hut.png"),
    )

    push!(summary_lines, "")
    push!(
        summary_lines,
        "| N | přímý součet [ms] | Barnes–Hut θ=0.5 [ms] | zrychlení | BH, $nt vlákna [ms] |",
    )
    push!(summary_lines, "|---:|---:|---:|---:|---:|")
    for (n, td, tb, tt) in zip(Ns, t_direct, t_bh, t_bh_threads)
        line = @sprintf(
            "| %d | %.2f | %.2f | %.1f× | %.2f |",
            n,
            td * 1e3,
            tb * 1e3,
            td / tb,
            tt * 1e3
        )
        push!(summary_lines, line)
    end
    push!(summary_lines, "")
    push!(
        summary_lines,
        "Medián chyby síly: " *
        join([@sprintf("θ=%.1f: %.1e", θ, e) for (θ, e) in zip(θs, errs)], ", "),
    )
    return nothing
end

# 4) Animace: srážka dvou diskových galaxií (Barnes–Hut + Verlet)
function galaxy_animation()
    rng = Xoshiro(2026)
    n = 1500
    a = disk_galaxy(
        n;
        rng,
        center = (-2.5, -1.6, 0.0),
        velocity = (0.3, 0.0, 0.0),
        radius = 1.0,
        inclination = 0.0,
    )
    b = disk_galaxy(
        n;
        rng,
        center = (2.5, 1.6, 0.0),
        velocity = (-0.3, 0.0, 0.0),
        radius = 1.0,
        inclination = 0.6,
    )
    sys = merge_systems(a, b)
    sim = Simulation(sys, VelocityVerlet(), BarnesHut(0.7))
    colors = [fill(:dodgerblue, n + 1); fill(:orangered, n + 1)]
    anim = Animation()
    dt, steps_per_frame, frames = 0.01, 16, 150
    E0 = total_energy(sys)
    for f in 0:frames
        f > 0 && run!(sim, dt, steps_per_frame)
        x = first.(sys.pos)
        y = [p[2] for p in sys.pos]
        plt = scatter(
            x,
            y;
            markercolor = colors,
            markersize = 1.2,
            markerstrokewidth = 0,
            alpha = 0.7,
            xlims = (-5.4, 5.4),
            ylims = (-4.05, 4.05),
            aspect_ratio = :equal,
            legend = false,
            axis = false,
            grid = false,
            background_color = :black,
            size = (480, 360),
            title = @sprintf("t = %.1f, N = %d, Barnes–Hut θ = 0.7", sys.t, nbodies(sys)),
            titlefontcolor = :white,
            titlefontsize = 10,
        )
        frame(anim, plt)
    end
    gif(anim, joinpath(OUT, "galaxies.gif"); fps = 20)
    push!(summary_lines, "")
    push!(
        summary_lines,
        @sprintf(
            "Srážka galaxií: %d těles, %d kroků, relativní změna energie %.1e",
            nbodies(sys),
            frames * steps_per_frame,
            abs((total_energy(sys) - E0) / E0)
        )
    )
    return nothing
end

kepler_figures()
figure_eight_figure()
barnes_hut_figure()
galaxy_animation()

open(joinpath(OUT, "summary.md"), "w") do io
    println(io, "### julia-nbody: výsledky\n")
    foreach(line -> println(io, line), summary_lines)
end
println(join(summary_lines, "\n"))
