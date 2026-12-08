-- Pure deterministic planetary configuration, topology, material catalog, astronomy, and Pass DAG library (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")

target("derivean-simulation")
    set_kind("static")
    set_languages("cxx20")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    set_languages("cxx20")
    add_files("test/**.cpp")
    remove_files("test/granular-surface-lab/ExportGranularSurfaceLab.cpp")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")

target("granular-surface-lab")
    set_kind("binary")
    set_languages("cxx20")
    set_default(false)
    add_files("test/granular-surface-lab/ExportGranularSurfaceLab.cpp")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")
