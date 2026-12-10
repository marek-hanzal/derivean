-- Pure C++23 SDL_GPU + Slang hardware renderer (`derivean-render`).
-- Slang compiles native Metal libraries and DXIL at build time. C23 `#embed` embeds both formats.

add_requires("libsdl3 3.4.20", {configs = {shared = false}})
add_requires("glm 1.0.3")
includes("packages/WebpDecoder.lua")
add_requires("derivean-webp-decoder 1.6.0", {system = false})

target("derivean-render")
    set_kind("static")
    set_languages("cxx23")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_deps("derivean-engine")
    add_packages("libsdl3", "glm", {public = true})
    add_packages("derivean-webp-decoder")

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
        local simulationIncludeDirectory = path.join(renderDirectory, "../@simulation/src")
        local sharedWaterViscosity = path.join(simulationIncludeDirectory, "material/fn/LiquidWaterViscosity.hpp")
        local compiledOutputRoot = path.join(renderDirectory, "../.out/shaders")
        local embeddedOutputPath = path.join(renderDirectory, "../.out/embedded/RenderResources.cpp")

        local targetFormat, targetExtension, targetSubdirectory
        if is_plat("macosx") then
            -- Slang invokes the Xcode Metal Toolchain for this native library target.
            targetFormat, targetExtension, targetSubdirectory = "metallib", ".metallib", "metal"
        else
            targetFormat, targetExtension, targetSubdirectory = "dxil", ".dxil", "dxil"
        end

        local entries = {}
        local shaderFiles = os.files(path.join(shaderIncludeDirectory, "**.slang"))
        table.sort(shaderFiles)
        local latestHeaderMtime = os.mtime(sharedWaterViscosity)
        for _, sharedHeader in ipairs(os.files(path.join(simulationIncludeDirectory, "surface/geometry/constant/*.inc"))) do
            latestHeaderMtime = math.max(latestHeaderMtime, os.mtime(sharedHeader))
        end
        local compilationRecipeMtime = os.mtime(path.join(renderDirectory, "xmake.lua"))
        for _, candidatePath in ipairs(shaderFiles) do
            local candidateName = path.filename(candidatePath)
            if not candidateName:endswith(".vert.slang") and
               not candidateName:endswith(".frag.slang") and
               not candidateName:endswith(".comp.slang") then
                latestHeaderMtime = math.max(latestHeaderMtime, os.mtime(candidatePath))
            end
        end
        for _, sourcePath in ipairs(shaderFiles) do
            local fileName = path.filename(sourcePath)
            local shaderStage, entryPointName
            if fileName:endswith(".vert.slang") then
                shaderStage, entryPointName = "vertex", "vsMain"
            elseif fileName:endswith(".frag.slang") then
                shaderStage, entryPointName = "fragment", "fsMain"
            elseif fileName:endswith(".comp.slang") then
                shaderStage, entryPointName = "compute", "csMain"
            end
            if shaderStage then
                local relativePath = path.unix(path.relative(sourcePath, shaderIncludeDirectory))
                local stemPath = relativePath:gsub("%.slang$", "")
                local outputPath = path.join(compiledOutputRoot, targetSubdirectory, stemPath .. targetExtension)
                os.mkdir(path.directory(outputPath))

                local needsCompile = not os.isfile(outputPath)
                if not needsCompile then
                    local outputMtime = os.mtime(outputPath)
                    if os.mtime(sourcePath) > outputMtime or compilationRecipeMtime > outputMtime then
                        needsCompile = true
                    elseif latestHeaderMtime > outputMtime and io.readfile(sourcePath):find("#include", 1, true) then
                        needsCompile = true
                    end
                end
                if needsCompile then
                    local arguments = {
                        sourcePath,
                        "-I", shaderIncludeDirectory,
                        "-I", simulationIncludeDirectory,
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
