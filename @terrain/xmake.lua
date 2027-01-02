-- GPU terrain geometry, landform sculpture, meso-scale surface evolution, VolumeStack SDF & procedural meshlets (`derivean-terrain`).
-- Strictly acyclic layer between headless CPU `@engine` and hardware renderer `@render` (zero `@render` includes).

add_rules("mode.release", "mode.debug")
set_languages("cxx23")
set_exceptions("cxx")

includes("../@engine")

add_requires("libsdl3 release-3.4.22", {configs = {shared = false}})
add_requires("glm 1.0.3")

target("derivean-terrain")
    set_default(false)
    set_kind("static")
    set_warnings("all", "extra")
    set_languages("cxx23")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/TerrainPrecompiledHeader.hpp")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_deps("derivean-engine", {public = true})
    add_packages("libsdl3", "glm", {public = true})

    on_load(function (target)
        local embeddedOutputPath = path.join(os.scriptdir(), "../.out/embedded/TerrainResources.cpp")
        if not os.isfile(embeddedOutputPath) then
            os.mkdir(path.directory(embeddedOutputPath))
            io.writefile(embeddedOutputPath, "// Placeholder generated at configure time.\n")
        end
        target:add("files", embeddedOutputPath)
    end)

    before_build(function (target)
        local slangCompiler = os.getenv("SLANGC") or "slangc"
        local terrainDirectory = os.scriptdir()
        local shaderIncludeDirectory = path.join(terrainDirectory, "shader")
        local compiledOutputRoot = path.join(terrainDirectory, "../.out/shaders/terrain")
        local embeddedOutputPath = path.join(terrainDirectory, "../.out/embedded/TerrainResources.cpp")

        local targetFormat, targetExtension, targetSubdirectory
        if is_plat("macosx") then
            targetFormat, targetExtension, targetSubdirectory = "metallib", ".metallib", "metal"
        else
            targetFormat, targetExtension, targetSubdirectory = "dxil", ".dxil", "dxil"
        end

        local entries = {}
        local shaderFiles = os.files(path.join(shaderIncludeDirectory, "**.slang"))
        table.sort(shaderFiles)
        local compilationRecipeModificationTime = os.mtime(path.join(terrainDirectory, "xmake.lua"))
        local resolvedModificationTimeCache = {}
        local function computeTransitiveShaderModificationTime(filePath, visiting)
            local normalizedPath = path.unix(path.absolute(filePath))
            if resolvedModificationTimeCache[normalizedPath] then
                return resolvedModificationTimeCache[normalizedPath]
            end
            if visiting[normalizedPath] then
                return os.mtime(filePath)
            end
            visiting[normalizedPath] = true
            local latestModificationTime = os.mtime(filePath)
            local content = os.isfile(filePath) and io.readfile(filePath) or ""
            for includeRelative in content:gmatch('#include%s+"([^"]+)"') do
                local includePath = path.join(shaderIncludeDirectory, includeRelative)
                if os.isfile(includePath) then
                    latestModificationTime = math.max(
                        latestModificationTime,
                        computeTransitiveShaderModificationTime(includePath, visiting)
                    )
                end
            end
            visiting[normalizedPath] = nil
            resolvedModificationTimeCache[normalizedPath] = latestModificationTime
            return latestModificationTime
        end

        for _, sourcePath in ipairs(shaderFiles) do
            local fileName = path.filename(sourcePath)
            local shaderStage, entryPointName
            if fileName:endswith(".vert.slang") then
                shaderStage, entryPointName = "vertex", "vertexMain"
            elseif fileName:endswith(".frag.slang") then
                shaderStage, entryPointName = "fragment", "fragmentMain"
            elseif fileName:endswith(".comp.slang") then
                shaderStage, entryPointName = "compute", "computeMain"
            end
            if shaderStage then
                local relativePath = path.unix(path.relative(sourcePath, shaderIncludeDirectory))
                local stemPath = relativePath:gsub("%.slang$", "")
                local outputPath = path.join(compiledOutputRoot, targetSubdirectory, stemPath .. targetExtension)
                os.mkdir(path.directory(outputPath))

                local needsCompile = not os.isfile(outputPath)
                if not needsCompile then
                    local outputModificationTime = os.mtime(outputPath)
                    local transitiveSourceModificationTime = computeTransitiveShaderModificationTime(sourcePath, {})
                    if transitiveSourceModificationTime > outputModificationTime or
                       compilationRecipeModificationTime > outputModificationTime then
                        needsCompile = true
                    end
                end
                if needsCompile then
                    local arguments = {
                        sourcePath,
                        "-I", shaderIncludeDirectory,
                        "-matrix-layout-column-major",
                        "-target", targetFormat,
                        "-entry", entryPointName,
                        "-stage", shaderStage,
                        "-o", outputPath,
                    }
                    if targetFormat == "dxil" then
                        table.insert(arguments, "-profile")
                        table.insert(arguments, "sm_6_2")
                        table.insert(arguments, "-DDERIVEAN_DXIL")
                    end
                    print("[slang-terrain] " .. relativePath .. " -> " .. path.unix(path.relative(outputPath, terrainDirectory)))
                    os.vrunv(slangCompiler, arguments)
                    os.touch(outputPath, {mtime = os.time()})
                end
                table.insert(entries, { key = "shader/" .. stemPath, file = path.unix(path.absolute(outputPath)) })
            end
        end

        import("EmbedResourceBundle", {rootdir = path.join(terrainDirectory, "xmake")})
        EmbedResourceBundle.generateEmbeddedResourceBundle({
            target = target,
            bundleName = "TerrainResources",
            namespaceName = "derivean::terrain",
            headerInclude = "resource/fn/EmbeddedTerrainResources.hpp",
            lookupFunctionName = "findEmbeddedTerrainResource",
            lookupReturnType = "EmbeddedResourceView",
            metricsFunctionName = "embeddedTerrainResourceBundleMetrics",
            metricsReturnType = "EmbeddedResourceBundleMetrics",
            generatorLabel = "@terrain/xmake.lua",
            embeddedOutputPath = embeddedOutputPath,
            compressedOutputPath = path.join(terrainDirectory, "../.out/embedded/TerrainResources.zst"),
            entries = entries,
        })
    end)

target("derivean-terrain-tests")
    set_kind("binary")
    set_default(false)
    set_warnings("all", "extra")
    set_languages("cxx23")
    set_policy("build.ccache", false)
    set_pcxxheader("xmake/TerrainPrecompiledHeader.hpp")
    add_files("test/**.cpp")
    add_includedirs("test")
    add_deps("derivean-terrain")
    set_targetdir("../.out/terrain")

    if is_plat("macosx") then
        add_frameworks("Cocoa", "Metal", "QuartzCore", "IOKit", "CoreVideo")
    end
