-- Pure deterministic planetary and material physics library (`derivean-simulation`).
-- Zero GPU, windowing, or UI dependencies; runnable both in-process and headless.
add_rules("mode.release", "mode.debug")

target("derivean-simulation")
    set_kind("static")
    set_languages("cxx20")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("derivean-diagnostics")
    set_kind("binary")
    set_languages("cxx20")
    add_files("tool/DiagnosticsMain.cpp")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")

target("simulation-tests")
    set_kind("binary")
    set_languages("cxx20")
    add_files("test/SimulationTestsMain.cpp")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")
