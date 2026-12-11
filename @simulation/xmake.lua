-- Pure deterministic planetary physics, topology, material catalog, astronomy, and cooling library (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")

target("derivean-simulation")
    set_kind("static")
    set_warnings("all", "extra")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    add_files("test/**.cpp")
    add_includedirs("test")
    add_deps("derivean-simulation")
    on_load(function (target)
        local buildDirectoryName = path.filename(get_config("builddir") or "")
        if buildDirectoryName == "build-asan" then
            target:set("targetdir", "../.out/simulation/asan")
        elseif buildDirectoryName == "build-tsan" then
            target:set("targetdir", "../.out/simulation/tsan")
        else
            target:set("targetdir", "../.out/simulation")
        end
    end)
