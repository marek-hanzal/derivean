-- Reference clock, astronomy and local laws (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")

-- Keep the standalone CPU target on the same #embed-capable compiler as the desktop build.
if is_plat("windows") and is_host("windows") then
    set_toolchains("clang-cl")
end

includes("../@world")

add_requires("highway 1.4.0", {configs = {shared = false, contrib = true}})

target("derivean-simulation")
    set_default(false)
    add_deps("derivean-world", {public = true})
    add_packages("highway", {public = true})
    set_kind("static")
    set_warnings("all", "extra")
    -- Xmake's built-in build.ccache expands the PCH via -E and strips -include-pch on cache misses (xmake#5858),
    -- defeating binary PCH loading on every edit and clean build.
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/SimulationPrecompiledHeader.hpp")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    -- Xmake's built-in build.ccache expands the PCH via -E and strips -include-pch on cache misses (xmake#5858),
    -- defeating binary PCH loading on every edit and clean build.
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/SimulationPrecompiledHeader.hpp")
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
