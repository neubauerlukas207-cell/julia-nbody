using Aqua

@testset "Aqua (kvalita balíčku)" begin
    # Test je stdlib jen pro testy; compat pro něj Pkg u extras neumí vyhodnotit.
    Aqua.test_all(
        NBody;
        persistent_tasks = false,
        deps_compat = (check_extras = (ignore = [:Test],),),
    )
end
