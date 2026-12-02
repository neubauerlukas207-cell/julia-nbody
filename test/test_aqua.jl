using Aqua

@testset "Aqua (kvalita balíčku)" begin
    Aqua.test_all(NBody; persistent_tasks = false)
end
