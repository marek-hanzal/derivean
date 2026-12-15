-- Camera, worker scheduling and Jolt lifecycle.

-- When cross-compiling Windows x64 on macOS via LLVM + xwin, xmake-repo's joltphysics invokes
-- CMake (which looks for Visual Studio) and emits MSVC-only /arch:AVX2 + /MD flags. Build the same
-- pinned v5.7.0 archive directly with xmake + llvm + static MT runtime instead.
if is_plat("windows") and not is_host("windows") then
    package("joltphysics")
        set_homepage("https://github.com/jrouwe/JoltPhysics")
        set_description("Jolt Physics (cross-compiled static MT x64 AVX2/FMA)")
        set_license("MIT")
        add_urls("https://github.com/jrouwe/JoltPhysics/archive/refs/tags/v$(version).tar.gz")
        add_versions("5.7.0", "9a0a405f2375dc4bd9f72486c56e1cbc7794c6a62e42fc48fadea45dfc93dacc")
        on_load(function (package)
            package:add("syslinks", "advapi32")
            package:add("defines",
                "JPH_DOUBLE_PRECISION",
                "JPH_DEBUG_RENDERER",
                "JPH_PROFILE_ENABLED",
                "JPH_OBJECT_LAYER_BITS=16",
                "JPH_USE_CPU_COMPUTE",
                "JPH_USE_SSE4_1", "JPH_USE_SSE4_2",
                "JPH_USE_AVX", "JPH_USE_AVX2",
                "JPH_USE_F16C", "JPH_USE_FMADD",
                "JPH_USE_LZCNT", "JPH_USE_TZCNT",
                package:is_debug() and "JPH_DEBUG" or "JPH_NO_DEBUG"
            )
            package:add("cxxflags", "-mavx2", "-mbmi", "-mpopcnt", "-mlzcnt", "-mf16c", "-mfma", "-mfpmath=sse")
        end)
        on_install("windows|x64", function (package)
            local mode_def = package:is_debug() and "JPH_DEBUG" or "JPH_NO_DEBUG"
            io.writefile("xmake.lua", [[
add_rules("mode.release", "mode.debug")
set_toolchains("llvm")
set_runtimes("MT")
set_languages("cxx17")
target("Jolt")
    set_kind("static")
    set_warnings("none")
    add_includedirs(".")
    add_headerfiles("(Jolt/**.h)", "(Jolt/**.inl)")
    add_files("Jolt/**.cpp")
    remove_files("Jolt/Compute/DX12/**.cpp", "Jolt/Compute/VK/**.cpp")
    remove_files("Jolt/ObjectStream/ObjectStream*.cpp", "Jolt/ObjectStream/TypeDeclarations.cpp")
    add_defines(
        "JPH_DOUBLE_PRECISION",
        "JPH_DEBUG_RENDERER",
        "JPH_PROFILE_ENABLED",
        "JPH_OBJECT_LAYER_BITS=16",
        "JPH_USE_CPU_COMPUTE",
        "JPH_USE_SSE4_1", "JPH_USE_SSE4_2",
        "JPH_USE_AVX", "JPH_USE_AVX2",
        "JPH_USE_F16C", "JPH_USE_FMADD",
        "JPH_USE_LZCNT", "JPH_USE_TZCNT",
        "]] .. mode_def .. [["
    )
    add_cxxflags("-O3", "-mavx2", "-mbmi", "-mpopcnt", "-mlzcnt", "-mf16c", "-mfma", "-mfpmath=sse", {force = true})
]])
            import("package.tools.xmake").install(package)
        end)
        on_test(function (package)
            assert(package:check_cxxsnippets({test = [[
                #include <Jolt/Jolt.h>
                #include <Jolt/RegisterTypes.h>
                void test() { JPH::RegisterDefaultAllocator(); }
            ]]}, {configs = {languages = "c++17"}}))
        end)
    package_end()
    add_requires("joltphysics 5.7.0")
else
    local jolt = {double_precision = true, object_stream = false}
    if is_plat("windows") then
        -- The engine compiles Jolt's headers with /arch:AVX2, and Jolt passes DVec3 by
        -- value only with AVX, so the library is built for the same instruction set.
        for _, set in ipairs({"sse4_1", "sse4_2", "avx", "avx2", "f16c", "fmadd", "lzcnt", "tzcnt"}) do jolt["inst_" .. set] = true end
    end
    add_requires("joltphysics 5.7.0", {configs = jolt})
end

add_requires("glm 1.0.3")

target("derivean-engine")
    add_deps("derivean-simulation", "derivean-world")
    set_kind("static")
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_packages("glm", "joltphysics", {public = true})

if is_plat("macosx") then
    target("derivean-planet-file-writer")
        set_kind("binary")
        set_default(false)
        set_warnings("all", "extra")
        set_languages("cxx23")
        add_files("test/planet-file-writer/PlanetFileWriter.cpp")
        add_deps("derivean-engine")
        set_targetdir("../.out/engine")
    target_end()
end

target("derivean-engine-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/**.cpp")
    remove_files("test/planet-restart/**.cpp", "test/planet-file-writer/**.cpp", "test/spatial-accuracy/**.cpp",
        "test/planet-reference/**.cpp", "test/spatial-interaction/**.cpp", "test/planet-diagnostics-replay/**.cpp",
        "test/motion-replay/**.cpp", "test/motion-reference/**.cpp")
    if is_plat("macosx") then
        add_deps("derivean-planet-file-writer", {inherit = false})
    end
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

target("derivean-planet-restart-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/planet-restart/**.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

target("derivean-spatial-accuracy-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/spatial-accuracy/**.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

target("derivean-planet-reference-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/planet-reference/**.cpp", "../@simulation/test/initial-reference/Isentrope.cpp",
        "../@simulation/test/initial-reference/Profile.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

target("derivean-motion-reference-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/motion-reference/**.cpp", "../@simulation/test/initial-reference/Isentrope.cpp",
        "../@simulation/test/initial-reference/Profile.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

target("derivean-spatial-interaction-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("test/spatial-interaction/**.cpp", "test/spatial-accuracy/flux/FluxReference.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine", "derivean-simulation", "derivean-world")
    set_targetdir("../.out/engine")

for _, name in ipairs({"planet-diagnostics", "motion-replay"}) do
    target("derivean-" .. name .. "-tests")
        set_kind("binary")
        set_default(false)
        set_warnings("all", "extra")
        set_languages("cxx23")
        add_files("test/planet-diagnostics-replay/**.cpp", "test/motion-replay/Replay.cpp",
            "test/motion-replay/Routes.cpp", "test/motion-replay/CheckReportedBalance.cpp",
            "test/planet-restart/FieldEvidence.cpp", "test/planet-restart/PlanetEvidence.cpp")
        if name == "motion-replay" then
            remove_files("test/planet-diagnostics-replay/PlanetDiagnosticsReplayMain.cpp")
            add_files("test/motion-replay/MotionReplayMain.cpp", "test/motion-replay/DayTime.cpp",
                "test/motion-replay/Rollback.cpp", "test/motion-replay/PressureLimit.cpp",
                "test/motion-replay/Scheduling.cpp",
                "test/planet-run/CheckPlanetDerivation.cpp",
                "test/planet-run/CheckPlanetRefinement.cpp")
        end
        add_includedirs("test", "../@simulation/test")
        add_deps("derivean-engine", "derivean-simulation", "derivean-world")
        set_targetdir("../.out/engine")
    target_end()
end
