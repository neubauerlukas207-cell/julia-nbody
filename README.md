# julia-nbody

[![CI](https://github.com/neubauerlukas207-cell/julia-nbody/actions/workflows/ci.yml/badge.svg)](https://github.com/neubauerlukas207-cell/julia-nbody/actions/workflows/ci.yml)

Gravitační simulace N těles jako Julia balíček `NBody`: tři integrátory (**Euler, Velocity Verlet, RK4**), **Barnes–Hut strom** pro velká N a průběžná kontrola **zachování energie a hybnosti**. Funguje v libovolném počtu rozměrů (quadtree ve 2D, octree ve 3D).

![Srážka dvou diskových galaxií](docs/galaxies.gif)

*Průlet dvou diskových galaxií po 1 500 hvězdách: Barnes–Hut (θ = 0,7) + Velocity Verlet, 2 400 kroků. Při blízkém průletu se vytáhnou slapová ramena a galaxie zůstanou gravitačně vázané. Animaci i grafy níže generuje CI při každém pushi (artefakt `figures`).*

## Integrátory a zachování energie

![Chyba energie a dráha pro tři integrátory](docs/kepler.png)

Keplerova dráha s výstředností 0,6, 400 kroků na oběh, 20 oběhů:

| integrátor | řád | sil na krok | max. relativní chyba energie | odchylka po 1 oběhu |
|---|---:|---:|---:|---:|
| Euler | 1 | 1 | 0,93 (těleso uletí) | 2,9 |
| Velocity Verlet | 2 | 1 | 1,8·10⁻³, **neroste** | 3,4·10⁻² |
| RK4 | 4 | 4 | 4,5·10⁻⁶, pomalu roste | 9,3·10⁻⁶ |

Verlet je symplektický: chyba energie jen osciluje kolem nuly (špičky v pericentru), i po tisících obězích. RK4 je na krátkém čase o řády přesnější, ale energie mu pomalu ujíždí. Euler přidává energii v každém kroku, takže se dráha rozmotá a těleso uletí.

## Barnes–Hut

![Přesnost a škálování Barnes–Hut](docs/barnes_hut.png)

Prostor se dělí na 2ᴰ podbuněk, dokud v listu není nejvýš `leaf_size` těles (výchozí 8). Každá buňka si pamatuje hmotnost a těžiště. Vzdálená buňka (`s/r < θ`) se při výpočtu síly nahradí jedním bodem. Buňka, ve které těleso samo leží, se neaproximuje nikdy, takže těleso nepůsobí samo na sebe ani při velkém θ. Po stavbě se strom přeskládá do pole buněk v pořadí do šířky (jen neprázdné děti, tělesa listů leží v paměti za sebou) a prochází se bez rekurze. Síly na jednotlivá tělesa se počítají ve více vláknech.

Plummerova koule na GitHub runneru, jedno vlákno (θ = 0,5, medián chyby síly 0,2 %):

| N | přímý součet | Barnes–Hut | zrychlení |
|---:|---:|---:|---:|
| 1 000 | 2,8 ms | 4,3 ms | 0,6× |
| 4 000 | 45 ms | 37 ms | 1,2× |
| 16 000 | 724 ms | 240 ms | 3,0× |
| 32 000 | 2,9 s | 0,57 s | **5,0×** |

Přímý součet počítá každou dvojici jen jednou (akce = reakce), proto se strom vyplatí až od zhruba 3 000 těles.

## Jak se používá

```julia
using NBody

sys = kepler_two_body(; a = 1.0, e = 0.6)                  # nebo plummer_sphere, disk_galaxy, figure_eight
sim = Simulation(sys, VelocityVerlet(), DirectSum())       # integrátor a model sil
res = run!(sim, kepler_period(1.0, 1.001) / 1000, 10_000; save_every = 100)

res.max_energy_error      # největší relativní změna energie
res.max_momentum_drift    # největší změna celkové hybnosti
res.energy, res.t         # průběh pro grafy

galaxy = merge_systems(disk_galaxy(2000; center = (-2, 0, 0)), disk_galaxy(2000; center = (2, 0, 0)))
run!(Simulation(galaxy, VelocityVerlet(), BarnesHut(0.7)), 0.01, 500)
```

| Soubor | Co dělá |
|---|---|
| `src/system.jl` | `System{D}`: polohy, rychlosti a hmotnosti jako `SVector`, G, Plummerovo změkčení ε |
| `src/forces.jl` | přímý součet O(N²) s využitím třetího Newtonova zákona |
| `src/barneshut.jl` | stavba stromu, přeskládání do pole, průchod se zásobníkem, vlákna |
| `src/integrators.jl` | Euler, Velocity Verlet (zrychlení přenáší mezi kroky), RK4, `run!` s diagnostikou |
| `src/diagnostics.jl` | kinetická a potenciální energie (konzistentní se změkčením), hybnost, moment hybnosti, těžiště |
| `src/initial.jl` | Keplerova dráha, osmička tří těles, Plummerova koule (Aarseth–Hénon–Wielen), disková galaxie |
| `examples/figures.jl` | grafy a animace (Plots.jl), souhrn do CI |

Pracovní pole se alokují jednou v `Simulation`, takže kroky s přímým součtem nealokují. Velocity Verlet počítá síly jen jednou za krok, protože zrychlení z konce kroku použije na začátku dalšího.

## Testy

`Pkg.test()` spustí **4 345 kontrol** (Test stdlib) na Julii 1.10 i 1.11 se dvěma vlákny:

- **Keplerova dráha se vrátí do výchozího bodu**: po jednom oběhu (e = 0 a 0,5) je odchylka u Verletu < 10⁻³ a u RK4 < 10⁻⁶. Po půl oběhu je těleso na druhé straně dráhy, takže test není triviální. Euler se při stejném kroku vrátí o několik řádů hůř.
- **Verlet drží energii lépe než Euler**: na 10 obězích s e = 0,6 je chyba Verletu < 2·10⁻³ a aspoň 50× menší než u Eulera. Verletu chyba v druhé polovině simulace neroste, Eulerovi ano.
- **Řád konvergence**: při zmenšení kroku na polovinu klesne chyba 2×, 4× a 16× (Euler 1, Verlet 2, RK4 4, tolerance ±0,25 v exponentu).
- **Barnes–Hut s θ = 0 odpovídá přímému součtu** (2D i 3D, se změkčením i bez, listy po 1 i 8 tělesech) na 10⁻¹² relativně. Chyba roste s θ. Tělesa ve stejném bodě nezacyklí stavbu stromu. Vlákna nemění výsledek ani v posledním bitu.
- **Zachování**: hybnost se drží na 10⁻¹² u všech tří integrátorů, moment hybnosti u Verletu na 10⁻¹¹ (u Eulera ne). Těžiště se pohybuje rovnoměrně přímočaře a osmička tří těles se po periodě vrátí na místo.
- **Fyzika počátečních podmínek**: energie a moment hybnosti Keplerovy dráhy odpovídají vzorcům, Plummerova koule splňuje viriálovou větu (2K/|W| ≈ 1) a má teoretickou energii −3π/64, galaxie má kruhové rychlosti √(GM(<r)/r).
- **Síla je záporný gradient potenciální energie**: kontrola numerickou derivací, aby energie a síly používaly stejné změkčení.
- **Aqua.jl**: nejednoznačné metody, chybějící compat, nepoužité závislosti, type piracy.

Že testy opravdu něco hlídají, jsem ověřil sedmi zanesenými chybami: chybějící druhé půlkopnutí ve Verletu, špatná váha v RK4, porušená akce a reakce, potenciál bez změkčení, strom bez hmotnosti přesunutého tělesa, list bez posledního tělesa a aproximace buňky, ve které těleso leží. Každou z nich testy zachytily. Při přepisu stromu na paralelní průchod testy navíc chytily skutečnou chybu, kdy si vlákna sdílela pracovní pole.

## Spuštění

```bash
julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# grafy a animace do examples/out/
julia --project=examples -e 'using Pkg; Pkg.develop(path = "."); Pkg.instantiate()'
julia -t auto --project=examples examples/figures.jl
```

Formátování hlídá JuliaFormatter (`.JuliaFormatter.toml`), v CI běží jako samostatný job.

## Omezení a další kroky

Barnes–Hut používá jen monopól (bez kvadrupólového členu) a strom se staví znovu v každém vyhodnocení sil. Integrátory mají pevný krok a soustava nemá kolize ani splývání těles. Další kroky: kvadrupólová korekce (větší θ při stejné přesnosti), adaptivní a individuální časové kroky pro blízká setkání, řazení těles podle Mortonovy křivky a GPU verze přímého součtu.
