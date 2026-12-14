-- Reference clock, astronomy and local laws (`derivean-simulation`).
-- CPU physics and contracts with zero GPU, windowing, or UI dependencies.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")

-- Keep the standalone CPU target on the same #embed-capable compiler as the desktop build.
if is_plat("windows") and is_host("windows") then
    set_toolchains("clang-cl")
end

includes("../@world")

target("derivean-simulation")
    set_default(false)
    add_deps("derivean-world")
    add_packages("boost", {public = true})
    set_kind("static")
    set_warnings("all", "extra")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})

target("simulation-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    add_files("test/**.cpp")
    remove_files("test/motion-reference/**.cpp", "test/motion-reference-layers/**.cpp")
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

target("simulation-motion-reference")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    add_files("test/motion-reference/**.cpp", "test/motion-reference-layers/**.cpp")
    add_includedirs("test")
    add_deps("derivean-simulation")
    set_targetdir("../.out/simulation")
