-- Pure deterministic planetary configuration, topology, material catalog, astronomy, and Pass DAG library (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")

target("derivean-simulation")
    set_kind("static")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    add_files("test/**.cpp")
    add_includedirs("test")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")
