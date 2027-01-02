-- Camera, worker scheduling and Jolt lifecycle.
add_rules("mode.release", "mode.debug")
set_languages("cxx23")
set_exceptions("cxx")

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

includes("../@simulation")

add_requires("glm 1.0.3")
add_requires("zstd v1.6.0", {configs = {shared = false, cmake = false}})

option("frame_profiler")
    set_default(true)
    set_showmenu(true)
    set_description("Enable built-in zero-allocation scoped frame profiler and mallocCountPerFrame telemetry")
option_end()

target("derivean-engine")
    set_default(false)
    add_deps("derivean-simulation", {public = true})
    set_kind("static")
    set_warnings("all", "extra")
    set_languages("cxx23")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/EnginePrecompiledHeader.hpp")
    add_defines(has_config("frame_profiler") and "DERIVEAN_ENABLE_FRAME_PROFILER=1" or "DERIVEAN_ENABLE_FRAME_PROFILER=0",
                {public = true})
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_packages("glm", "joltphysics", "zstd", {public = true})

target("derivean-engine-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/EnginePrecompiledHeader.hpp")
    add_files("test/**.cpp")
    add_includedirs("test", "../@simulation/test")
    add_deps("derivean-engine")
    set_targetdir("../.out/engine")
