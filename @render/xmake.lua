-- Pure C++23 SDL_GPU + Slang hardware renderer (`derivean-render`).
-- Slang compiles native Metal libraries and DXIL at build time. C23 `#embed` embeds shaders & textures.

includes("../@terrain")
includes("packages/WebpDecoder.lua")

add_requires("derivean-webp-decoder 1.6.0")
add_requires("rmlui 6.3", {configs = {shared = false, freetype = true, lua = false, svg = false}})

target("derivean-render")
    set_default(false)
    set_kind("static")
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_deps("derivean-terrain", {public = true})
    add_packages("derivean-webp-decoder", "rmlui", {public = true})
    if is_plat("windows") then
        add_syslinks("ws2_32", "advapi32", {public = true})
    end

    on_load(function (target)
        local embeddedOutputPath = path.join(os.scriptdir(), "../.out/embedded/RenderResources.cpp")
        if not os.isfile(embeddedOutputPath) then
            os.mkdir(path.directory(embeddedOutputPath))
            io.writefile(embeddedOutputPath, "// Placeholder generated at configure time.\n")
        end
        target:add("files", embeddedOutputPath)
    end)

    before_build(function (target)
        local slangCompiler = os.getenv("SLANGC") or "slangc"
        local renderDirectory = os.scriptdir()
        local shaderIncludeDirectory = path.join(renderDirectory, "shader")
        local terrainShaderIncludeDirectory = path.join(renderDirectory, "../@terrain/shader")
        local compiledOutputRoot = path.join(renderDirectory, "../.out/shaders")
        local embeddedOutputPath = path.join(renderDirectory, "../.out/embedded/RenderResources.cpp")

        local targetFormat, targetExtension, targetSubdirectory
        if is_plat("macosx") then
            targetFormat, targetExtension, targetSubdirectory = "metallib", ".metallib", "metal"
        else
            targetFormat, targetExtension, targetSubdirectory = "dxil", ".dxil", "dxil"
        end

        local entries = {}
        local shaderFiles = os.files(path.join(shaderIncludeDirectory, "**.slang"))
        table.sort(shaderFiles)
        local compilationRecipeMtime = os.mtime(path.join(renderDirectory, "xmake.lua"))
        local resolvedMaxMtimeCache = {}
        local function computeTransitiveShaderMtime(filePath, visiting)
            local normalizedPath = path.unix(path.absolute(filePath))
            if resolvedMaxMtimeCache[normalizedPath] then
                return resolvedMaxMtimeCache[normalizedPath]
            end
            if visiting[normalizedPath] then
                return os.mtime(filePath)
            end
            visiting[normalizedPath] = true
            local maxMtime = os.mtime(filePath)
            local content = os.isfile(filePath) and io.readfile(filePath) or ""
            for includeRelative in content:gmatch('#include%s+"([^"]+)"') do
                local includePath = path.join(shaderIncludeDirectory, includeRelative)
                local terrainIncludePath = path.join(terrainShaderIncludeDirectory, includeRelative)
                if os.isfile(includePath) then
                    maxMtime = math.max(maxMtime, computeTransitiveShaderMtime(includePath, visiting))
                elseif os.isfile(terrainIncludePath) then
                    maxMtime = math.max(maxMtime, computeTransitiveShaderMtime(terrainIncludePath, visiting))
                end
            end
            visiting[normalizedPath] = nil
            resolvedMaxMtimeCache[normalizedPath] = maxMtime
            return maxMtime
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
                    local outputMtime = os.mtime(outputPath)
                    local transitiveSourceMtime = computeTransitiveShaderMtime(sourcePath, {})
                    if transitiveSourceMtime > outputMtime or compilationRecipeMtime > outputMtime then
                        needsCompile = true
                    end
                end
                if needsCompile then
                    if targetFormat == "metallib" and shaderStage == "vertex" then
                        local metalSourcePath = outputPath .. ".metal"
                        local metalAirPath = outputPath .. ".air"
                        local metalArguments = {
                            sourcePath,
                            "-I", shaderIncludeDirectory,
                            "-I", terrainShaderIncludeDirectory,
                            "-matrix-layout-column-major",
                            "-target", "metal",
                            "-entry", entryPointName,
                            "-stage", shaderStage,
                            "-o", metalSourcePath,
                        }
                        print("[slang+metal-invariant] " .. relativePath .. " -> " .. path.unix(path.relative(outputPath, renderDirectory)))
                        os.vrunv(slangCompiler, metalArguments)
                        local metalSource = io.readfile(metalSourcePath)
                        local patchedSource = metalSource:gsub("%[%[position%]%]", "[[position]] [[invariant]]")
                        io.writefile(metalSourcePath, patchedSource)
                        os.vrunv("xcrun", {"-sdk", "macosx", "metal", "-std=metal3.0", "-fpreserve-invariance", "-c", metalSourcePath, "-o", metalAirPath})
                        os.vrunv("xcrun", {"-sdk", "macosx", "metallib", metalAirPath, "-o", outputPath})
                        os.tryrm(metalSourcePath)
                        os.tryrm(metalAirPath)
                    else
                        local arguments = {
                            sourcePath,
                            "-I", shaderIncludeDirectory,
                            "-I", terrainShaderIncludeDirectory,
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
                        print("[slang] " .. relativePath .. " -> " .. path.unix(path.relative(outputPath, renderDirectory)))
                        os.vrunv(slangCompiler, arguments)
                    end
                    os.touch(outputPath, {mtime = os.time()})
                end
                table.insert(entries, { key = "shader/" .. stemPath, file = path.unix(path.absolute(outputPath)) })
            end
        end

        local assetDirectory = path.join(renderDirectory, "assets")
        local imageFiles = os.files(path.join(assetDirectory, "**.webp"))
        table.sort(imageFiles)
        for _, imagePath in ipairs(imageFiles) do
            local relativePath = path.unix(path.relative(imagePath, assetDirectory))
            table.insert(entries, {key = "image/" .. relativePath, file = path.unix(path.absolute(imagePath))})
        end

        local volumeFiles = os.files(path.join(assetDirectory, "**.r16f"))
        table.sort(volumeFiles)
        for _, volumePath in ipairs(volumeFiles) do
            local relativePath = path.unix(path.relative(volumePath, assetDirectory))
            table.insert(entries, {key = "volume/" .. relativePath, file = path.unix(path.absolute(volumePath))})
        end

        local fontFiles = os.files(path.join(assetDirectory, "fonts/**.ttf"))
        table.sort(fontFiles)
        for _, fontPath in ipairs(fontFiles) do
            local relativePath = path.unix(path.relative(fontPath, assetDirectory))
            table.insert(entries, {key = relativePath, file = path.unix(path.absolute(fontPath))})
        end

        import("EmbedResourceBundle", {rootdir = path.join(renderDirectory, "../@terrain/xmake")})
        EmbedResourceBundle.generateEmbeddedResourceBundle({
            target = target,
            bundleName = "RenderResources",
            namespaceName = "derivean::render",
            headerInclude = "resource/fn/EmbeddedResources.hpp",
            lookupFunctionName = "findEmbeddedRenderResource",
            lookupReturnType = "terrain::EmbeddedResourceView",
            metricsFunctionName = "embeddedRenderResourceBundleMetrics",
            metricsReturnType = "terrain::EmbeddedResourceBundleMetrics",
            generatorLabel = "@render/xmake.lua",
            embeddedOutputPath = embeddedOutputPath,
            compressedOutputPath = path.join(renderDirectory, "../.out/embedded/RenderResources.zst"),
            entries = entries,
        })
    end)
