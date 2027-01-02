-- Standalone single-binary native C++23 3D Sandbox & Showcase Islands (`derivean-sandbox`).
-- Strictly linear dependency stack: @core <- @world <- @simulation <- @engine <- @terrain <- @render <- @sandbox (zero @app dependency).
set_xmakever("3.1.2")
set_project("derivean-sandbox")
set_allowedplats("macosx", "windows")
set_allowedarchs("macosx|arm64", "windows|x64")
set_languages("cxx23")
set_exceptions("cxx")
add_rules("mode.release", "mode.debug")

if is_plat("windows") then
    set_runtimes("MT")
    if is_host("windows") then
        set_toolchains("clang-cl")
        -- Xmake 3.1.2 can map C++23 to c++latest for clang-cl. Pass the exact dialect to Clang.
        rule("pin-clang-cl-cxx23")
            on_load(function (target)
                target:set("languages", {})
                target:add("cxxflags", "/clang:-std=c++23", {force = true})
            end)
        rule_end()
        add_rules("pin-clang-cl-cxx23")
    else
        set_toolchains("llvm")
    end
end

includes("../@render")

add_requires("nlohmann_json v3.12.0")

rule("embed-sandbox-resources")
    on_load(function (target)
        local embeddedOutputPath = path.join(os.scriptdir(), "../.out/embedded/SandboxResources.cpp")
        if not os.isfile(embeddedOutputPath) then
            os.mkdir(path.directory(embeddedOutputPath))
            io.writefile(embeddedOutputPath, "// Placeholder generated at configure time.\n")
        end
        target:add("files", embeddedOutputPath)
    end)

    before_build(function (target)
        local sandboxDirectory = os.scriptdir()
        local interfaceDirectory = path.join(sandboxDirectory, "ui")
        local embeddedOutputPath = path.join(sandboxDirectory, "../.out/embedded/SandboxResources.cpp")

        local embeddedEntries = {}
        local interfaceFiles = os.files(path.join(interfaceDirectory, "**"))
        table.sort(interfaceFiles)
        for _, filePath in ipairs(interfaceFiles) do
            if os.isfile(filePath) then
                local relativePath = path.unix(path.relative(filePath, interfaceDirectory))
                table.insert(embeddedEntries, { key = relativePath, file = path.unix(path.absolute(filePath)) })
            end
        end

        import("EmbedResourceBundle", {rootdir = path.join(sandboxDirectory, "../@terrain/xmake")})
        EmbedResourceBundle.generateEmbeddedResourceBundle({
            target = target,
            bundleName = "SandboxResources",
            namespaceName = "derivean::sandbox",
            headerInclude = "resource/fn/SandboxResources.hpp",
            lookupFunctionName = "findEmbeddedSandboxResource",
            lookupReturnType = "terrain::EmbeddedResourceView",
            metricsFunctionName = "embeddedSandboxResourceBundleMetrics",
            metricsReturnType = "terrain::EmbeddedResourceBundleMetrics",
            generatorLabel = "@sandbox/xmake.lua",
            embeddedOutputPath = embeddedOutputPath,
            compressedOutputPath = path.join(sandboxDirectory, "../.out/embedded/SandboxResources.zst"),
            entries = embeddedEntries,
        })
    end)

target("derivean-sandbox")
    set_kind("binary")
    set_warnings("all", "extra")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/SandboxPrecompiledHeader.hpp")
    add_rules("embed-sandbox-resources")
    add_files("src/**.cpp")
    add_includedirs("src")
    add_deps("derivean-render")
    add_packages("nlohmann_json")
    set_targetdir("../.out/sandbox")

    if is_plat("macosx") then
        add_frameworks("Cocoa", "Metal", "QuartzCore", "IOKit", "CoreVideo")
        if is_mode("release") then
            add_ldflags("-Wl,-dead_strip", {force = true})
        end
    end
