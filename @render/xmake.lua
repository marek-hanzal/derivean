-- Pure C++23 SDL_GPU + Slang hardware renderer (`derivean-render`).
-- Slang compiles native Metal libraries and DXIL at build time. C23 `#embed` embeds shaders & textures.

includes("../@engine")
includes("packages/WebpDecoder.lua")

add_requires("libsdl3 release-3.4.22", {configs = {shared = false}})
add_requires("glm 1.0.3")
add_requires("derivean-webp-decoder 1.6.0")
add_requires("rmlui 6.3", {configs = {shared = false, freetype = true, lua = false, svg = false}})

target("derivean-render")
    set_default(false)
    set_kind("static")
    set_warnings("all", "extra")
    set_languages("cxx23")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_deps("derivean-engine", {public = true})
    add_packages("libsdl3", "glm", "derivean-webp-decoder", "rmlui", {public = true})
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
                if os.isfile(includePath) then
                    maxMtime = math.max(maxMtime, computeTransitiveShaderMtime(includePath, visiting))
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

        os.mkdir(path.directory(embeddedOutputPath))
        local lines = {
            "// Auto-generated by @render/xmake.lua - DO NOT EDIT.",
            "#include \"resource/fn/EmbeddedResources.hpp\"",
            "#if defined(__clang__)",
            "#pragma clang diagnostic push",
            "#pragma clang diagnostic ignored \"-Wc23-extensions\"",
            "#endif",
            "namespace derivean::render {",
            "namespace {",
        }
        for entryIndex, entry in ipairs(entries) do
            local fileHash = hash.sha256(entry.file)
            table.insert(lines, string.format("// %s sha256=%s", entry.key, fileHash))
            table.insert(lines, string.format("alignas(16) constexpr std::uint8_t kRenderResource%d[] = {\n#embed \"%s\"\n};", entryIndex, entry.file))
        end
        table.insert(lines, "struct EmbeddedResourceEntry { std::string_view resourcePath; const std::uint8_t* dataPointer; std::size_t byteCount; };")
        table.insert(lines, "constexpr EmbeddedResourceEntry kRenderResourceEntries[] = {")
        for entryIndex, entry in ipairs(entries) do
            table.insert(lines, string.format("    {\"%s\", kRenderResource%d, sizeof(kRenderResource%d)},", entry.key, entryIndex, entryIndex))
        end
        table.insert(lines, "};")
        table.insert(lines, "} // namespace")
        table.insert(lines, "EmbeddedResourceView findEmbeddedRenderResource(std::string_view resourcePath) noexcept {")
        table.insert(lines, "    for (const auto& entry : kRenderResourceEntries) {")
        table.insert(lines, "        if (entry.resourcePath == resourcePath) {")
        table.insert(lines, "            return EmbeddedResourceView{entry.dataPointer, entry.byteCount};")
        table.insert(lines, "        }")
        table.insert(lines, "    }")
        table.insert(lines, "    return EmbeddedResourceView{nullptr, 0};")
        table.insert(lines, "}")
        table.insert(lines, "} // namespace derivean::render")
        table.insert(lines, "#if defined(__clang__)")
        table.insert(lines, "#pragma clang diagnostic pop")
        table.insert(lines, "#endif")

        local generatedContent = table.concat(lines, "\n") .. "\n"
        local existingContent = os.isfile(embeddedOutputPath) and io.readfile(embeddedOutputPath) or nil
        if existingContent ~= generatedContent then
            io.writefile(embeddedOutputPath, generatedContent)
        end
    end)
