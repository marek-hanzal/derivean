-- Standalone single-binary native C++23 Archetype & Material Lookdev Catalog (`derivean-catalog`).
-- Strictly linear dependency stack: @core <- @world <- @simulation <- @engine <- @terrain <- @render <- @catalog (zero @app dependency).
set_xmakever("3.1.2")
set_project("derivean-catalog")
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

rule("embed-catalog-resources")
    on_load(function (target)
        local embeddedOutputPath = path.join(os.scriptdir(), "../.out/embedded/CatalogResources.cpp")
        if not os.isfile(embeddedOutputPath) then
            os.mkdir(path.directory(embeddedOutputPath))
            io.writefile(embeddedOutputPath, "// Placeholder generated at configure time.\n")
        end
        target:add("files", embeddedOutputPath)
    end)

    before_build(function (target)
        local slangCompiler = os.getenv("SLANGC") or "slangc"
        local catalogDirectory = os.scriptdir()
        local catalogShaderDirectory = path.join(catalogDirectory, "shader")
        local catalogInterfaceDirectory = path.join(catalogDirectory, "ui")
        local renderShaderDirectory = path.join(catalogDirectory, "../@render/shader")
        local terrainShaderDirectory = path.join(catalogDirectory, "../@terrain/shader")
        local compiledOutputRoot = path.join(catalogDirectory, "../.out/shaders/catalog")
        local embeddedOutputPath = path.join(catalogDirectory, "../.out/embedded/CatalogResources.cpp")

        local targetFormat, targetExtension, targetSubdirectory
        if is_plat("macosx") then
            targetFormat, targetExtension, targetSubdirectory = "metallib", ".metallib", "metal"
        else
            targetFormat, targetExtension, targetSubdirectory = "dxil", ".dxil", "dxil"
        end

        local catalogShaderEntries = {
            { file = "CatalogTurntable.vert.slang", stage = "vertex", entry = "vertexMain", key = "shader/CatalogTurntable.vert" },
            { file = "CatalogBakeSpecimenVolume.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogBakeSpecimenVolume.comp" },
            { file = "CatalogTurntableRaymarch.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogTurntableRaymarch.comp" },
            { file = "CatalogTurntableResolveLandform.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogTurntableResolveLandform.comp" },
            { file = "CatalogTurntableResolveColumns.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogTurntableResolveColumns.comp" },
            { file = "CatalogTurntableShade.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogTurntableShade.frag" },
            { file = "CatalogMacroBakeHeightfield.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogMacroBakeHeightfield.comp" },
            { file = "CatalogMacroBakeOcclusion.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogMacroBakeOcclusion.comp" },
            { file = "CatalogMacroSubdivideQuadtree.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogMacroSubdivideQuadtree.comp" },
            { file = "CatalogMacroSkyBackdrop.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogMacroSkyBackdrop.frag" },
            { file = "CatalogMacroLandscape.vert.slang", stage = "vertex", entry = "vertexMain", key = "shader/CatalogMacroLandscape.vert" },
            { file = "CatalogMacroLandscape.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogMacroLandscape.frag" },
            { file = "CatalogMacroWaterSurface.vert.slang", stage = "vertex", entry = "vertexMain", key = "shader/CatalogMacroWaterSurface.vert" },
            { file = "CatalogMacroWaterSurface.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogMacroWaterSurface.frag" },
            { file = "CatalogReferenceGrid.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogReferenceGrid.frag" },
            { file = "CatalogBuildPrismaticColumns.comp.slang", stage = "compute", entry = "computeMain", key = "shader/CatalogBuildPrismaticColumns.comp" },
            { file = "CatalogPrismaticColumnsVisibility.vert.slang", stage = "vertex", entry = "vertexMain", key = "shader/CatalogPrismaticColumnsVisibility.vert" },
            { file = "CatalogPrismaticColumnsVisibility.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogPrismaticColumnsVisibility.frag" },
            { file = "CatalogPrismaticColumnsShadow.vert.slang", stage = "vertex", entry = "vertexMain", key = "shader/CatalogPrismaticColumnsShadow.vert" },
            { file = "CatalogPrismaticColumnsDepthOnly.frag.slang", stage = "fragment", entry = "fragmentMain", key = "shader/CatalogPrismaticColumnsDepthOnly.frag" },
        }

        local resolvedModificationCache = {}
        local function computeTransitiveShaderModificationTime(filePath, visiting)
            local normalizedPath = path.unix(path.absolute(filePath))
            if resolvedModificationCache[normalizedPath] then
                return resolvedModificationCache[normalizedPath]
            end
            if visiting[normalizedPath] then
                return os.mtime(filePath)
            end
            visiting[normalizedPath] = true
            local latestTime = os.mtime(filePath)
            local content = os.isfile(filePath) and io.readfile(filePath) or ""
            for includeRelative in content:gmatch('#include%s+"([^"]+)"') do
                local catalogInclude = path.join(catalogShaderDirectory, includeRelative)
                local renderInclude = path.join(renderShaderDirectory, includeRelative)
                local terrainInclude = path.join(terrainShaderDirectory, includeRelative)
                if os.isfile(catalogInclude) then
                    latestTime = math.max(latestTime, computeTransitiveShaderModificationTime(catalogInclude, visiting))
                elseif os.isfile(renderInclude) then
                    latestTime = math.max(latestTime, computeTransitiveShaderModificationTime(renderInclude, visiting))
                elseif os.isfile(terrainInclude) then
                    latestTime = math.max(latestTime, computeTransitiveShaderModificationTime(terrainInclude, visiting))
                end
            end
            visiting[normalizedPath] = nil
            resolvedModificationCache[normalizedPath] = latestTime
            return latestTime
        end

        local recipeModificationTime = os.mtime(path.join(catalogDirectory, "xmake.lua"))
        local embeddedEntries = {}
        for _, specification in ipairs(catalogShaderEntries) do
            local sourcePath = path.join(catalogShaderDirectory, specification.file)
            local stemName = specification.file:gsub("%.slang$", "")
            local outputPath = path.join(compiledOutputRoot, targetSubdirectory, stemName .. targetExtension)
            os.mkdir(path.directory(outputPath))

            local needsCompile = not os.isfile(outputPath)
            if not needsCompile then
                local outputTime = os.mtime(outputPath)
                local sourceTime = computeTransitiveShaderModificationTime(sourcePath, {})
                if sourceTime > outputTime or recipeModificationTime > outputTime then
                    needsCompile = true
                end
            end
            if needsCompile then
                local arguments = {
                    sourcePath,
                    "-I", renderShaderDirectory,
                    "-I", terrainShaderDirectory,
                    "-I", catalogShaderDirectory,
                    "-matrix-layout-column-major",
                    "-target", targetFormat,
                    "-entry", specification.entry,
                    "-stage", specification.stage,
                    "-o", outputPath,
                }
                if targetFormat == "dxil" then
                    table.insert(arguments, "-profile")
                    table.insert(arguments, "sm_6_2")
                    table.insert(arguments, "-DDERIVEAN_DXIL")
                end
                print("[slang-catalog] " .. specification.file .. " -> " .. path.unix(path.relative(outputPath, catalogDirectory)))
                os.vrunv(slangCompiler, arguments)
                os.touch(outputPath, {mtime = os.time()})
            end
            table.insert(embeddedEntries, { key = specification.key, file = path.unix(path.absolute(outputPath)) })
        end

        local interfaceFiles = os.files(path.join(catalogInterfaceDirectory, "**"))
        table.sort(interfaceFiles)
        for _, filePath in ipairs(interfaceFiles) do
            if os.isfile(filePath) then
                local relativePath = path.unix(path.relative(filePath, catalogInterfaceDirectory))
                table.insert(embeddedEntries, { key = relativePath, file = path.unix(path.absolute(filePath)) })
            end
        end

        import("EmbedResourceBundle", {rootdir = path.join(catalogDirectory, "../@terrain/xmake")})
        EmbedResourceBundle.generateEmbeddedResourceBundle({
            target = target,
            bundleName = "CatalogResources",
            namespaceName = "derivean::catalog",
            headerInclude = "resource/fn/CatalogResources.hpp",
            lookupFunctionName = "findEmbeddedCatalogResource",
            lookupReturnType = "terrain::EmbeddedResourceView",
            metricsFunctionName = "embeddedCatalogResourceBundleMetrics",
            metricsReturnType = "terrain::EmbeddedResourceBundleMetrics",
            generatorLabel = "@catalog/xmake.lua",
            embeddedOutputPath = embeddedOutputPath,
            compressedOutputPath = path.join(catalogDirectory, "../.out/embedded/CatalogResources.zst"),
            entries = embeddedEntries,
        })
    end)

target("derivean-catalog")
    set_kind("binary")
    set_warnings("all", "extra")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/CatalogPrecompiledHeader.hpp")
    add_rules("embed-catalog-resources")
    add_files("src/**.cpp")
    add_includedirs("src")
    add_deps("derivean-render")
    set_targetdir("../.out/catalog")

    if is_plat("macosx") then
        add_frameworks("Cocoa", "Metal", "QuartzCore", "IOKit", "CoreVideo")
        if is_mode("release") then
            add_ldflags("-Wl,-dead_strip", {force = true})
        end
    end
