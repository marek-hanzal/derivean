-- Reference planet, clock, astronomy and insolation (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")

-- Keep the standalone CPU target on the same #embed-capable compiler as the desktop build.
if is_plat("windows") and is_host("windows") then
    set_toolchains("clang-cl")
end

includes("../@world")
add_requires("nlohmann_json v3.12.0")

target("derivean-simulation")
    add_deps("derivean-world")
    set_kind("static")
    set_warnings("all", "extra")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    add_files("test/**.cpp")
    add_files("../@world/test/**.cpp")
    add_includedirs("test")
    add_packages("nlohmann_json")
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

target("planet-query")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    add_files("cli/**.cpp")
    add_includedirs("cli")
    add_deps("derivean-simulation")
    add_packages("nlohmann_json")
    set_targetdir("../.out/simulation")
    set_basename("derivean-simulation")
