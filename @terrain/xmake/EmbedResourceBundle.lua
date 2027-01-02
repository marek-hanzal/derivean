-- Shared build-time solid Zstandard bundler for C23 `#embed` resource tables across @terrain, @render, @app, @catalog, @sandbox.
-- Compresses each module's embedded resources into a single deterministic zstd frame (level 19 with content checksum)
-- and emits a tiny manifest C++ source that delegates runtime decompression to derivean::terrain::EmbeddedResourceBundle.

import("core.base.bytes")
import("lib.detect.find_tool")

local kBundleFormatVersion = "derivean-zstd-bundle-v3-level19-multiframe-string-id"
local kCompressionLevel = 19
local kEntryAlignmentBytes = 16
local kMultiFrameThresholdBytes = 2 * 1024 * 1024

local function readBinaryFile(filePath)
    local handle = assert(io.open(filePath, "rb"), "Failed to open resource file for reading: " .. filePath)
    local content = handle:read("*a")
    handle:close()
    return content
end

local function writeBinaryFile(filePath, content)
    local handle = assert(io.open(filePath, "wb"), "Failed to open file for writing: " .. filePath)
    handle:write(content)
    handle:close()
end

local function encodeSecondOrderSixteenBitDeltaByteSplit(rawBytes)
    local elementCount = #rawBytes // 2
    local lowPlane = {}
    local highPlane = {}
    local previousFirst = 0
    local previousSecond = 0
    local stringByte = string.byte
    local stringChar = string.char
    for elementIndex = 1, elementCount do
        local lowByte, highByte = stringByte(rawBytes, 2 * elementIndex - 1, 2 * elementIndex)
        local sampleValue = lowByte + (highByte << 8)
        local predictedValue = (2 * previousFirst - previousSecond) & 0xFFFF
        local residualUnsigned = (sampleValue - predictedValue) & 0xFFFF
        local signMask = (residualUnsigned & 0x8000) ~= 0 and 0xFFFF or 0
        local zigzagValue = ((residualUnsigned << 1) ~ signMask) & 0xFFFF
        lowPlane[elementIndex] = stringChar(zigzagValue & 0xFF)
        highPlane[elementIndex] = stringChar((zigzagValue >> 8) & 0xFF)
        previousSecond = previousFirst
        previousFirst = sampleValue
    end
    return table.concat(lowPlane) .. table.concat(highPlane)
end

local function selectFilterKind(filePath, fileSize)
    if filePath:endswith(".r16f") and fileSize > 0 and (fileSize % 2) == 0 then
        return "SecondOrderSixteenBitDeltaByteSplit"
    end
    return "None"
end

local function findZstdPackage(target)
    if not target then
        return nil
    end
    local visited = {}
    local function visit(currentTarget)
        if not currentTarget or visited[currentTarget:name()] then
            return nil
        end
        visited[currentTarget:name()] = true
        local packageInstance = currentTarget:pkg("zstd")
        if packageInstance and packageInstance:enabled() then
            return packageInstance
        end
        for _, dependency in pairs(currentTarget:deps() or {}) do
            local found = visit(dependency)
            if found then
                return found
            end
        end
        return nil
    end
    return visit(target)
end

local function tryCompressWithPython(rawBundlePath, compressedOutputPath)
    local pythonTool = find_tool("python3") or find_tool("python")
    if not pythonTool then
        return false
    end
    local script = [[
import sys
from pathlib import Path
raw = Path(sys.argv[1]).read_bytes()
level = int(sys.argv[3])
compressed = None
try:
    import compression.zstd as zstd
    compressed = zstd.compress(
        raw,
        options={
            zstd.CompressionParameter.compression_level: level,
            zstd.CompressionParameter.checksum_flag: 1,
        },
    )
except Exception:
    try:
        import zstandard
        compressor = zstandard.ZstdCompressor(level=level, write_checksum=True, write_content_size=True)
        compressed = compressor.compress(raw)
    except Exception:
        sys.exit(42)
Path(sys.argv[2]).write_bytes(compressed)
]]
    local succeeded = false
    try {
        function ()
            os.vrunv(pythonTool.program, {"-c", script, rawBundlePath, compressedOutputPath, tostring(kCompressionLevel)})
            succeeded = os.isfile(compressedOutputPath)
        end
    }
    return succeeded
end

local function tryCompressWithHostZstdPackage(target, rawBundlePath, compressedOutputPath, embeddedDirectory)
    if not target or os.host() ~= target:plat() then
        return false
    end
    local zstdPackage = findZstdPackage(target)
    if not zstdPackage then
        return false
    end

    local executableName = os.host() == "windows" and "derivean-host-zstd-compress.exe" or "derivean-host-zstd-compress"
    local executablePath = path.join(embeddedDirectory, executableName)
    if not os.isfile(executablePath) then
        local sourcePath = path.join(embeddedDirectory, "derivean-host-zstd-compress.c")
        io.writefile(sourcePath, [[
#include <stdio.h>
#include <stdlib.h>
#include <zstd.h>

int main(int argc, char** argv) {
    if (argc != 4) {
        return 2;
    }
    FILE* input = fopen(argv[1], "rb");
    if (!input) {
        return 3;
    }
    if (fseek(input, 0, SEEK_END) != 0) {
        fclose(input);
        return 4;
    }
    long sizeLong = ftell(input);
    if (sizeLong < 0) {
        fclose(input);
        return 5;
    }
    rewind(input);
    size_t rawSize = (size_t)sizeLong;
    void* rawBuffer = malloc(rawSize > 0 ? rawSize : 1);
    if (!rawBuffer || (rawSize > 0 && fread(rawBuffer, 1, rawSize, input) != rawSize)) {
        free(rawBuffer);
        fclose(input);
        return 6;
    }
    fclose(input);

    int level = atoi(argv[3]);
    size_t bound = ZSTD_compressBound(rawSize);
    void* outBuffer = malloc(bound > 0 ? bound : 1);
    ZSTD_CCtx* context = ZSTD_createCCtx();
    if (!outBuffer || !context) {
        ZSTD_freeCCtx(context);
        free(outBuffer);
        free(rawBuffer);
        return 7;
    }
    ZSTD_CCtx_setParameter(context, ZSTD_c_compressionLevel, level);
    ZSTD_CCtx_setParameter(context, ZSTD_c_checksumFlag, 1);
    size_t written = ZSTD_compress2(context, outBuffer, bound, rawBuffer, rawSize);
    ZSTD_freeCCtx(context);
    free(rawBuffer);
    if (ZSTD_isError(written)) {
        free(outBuffer);
        return 8;
    }
    FILE* output = fopen(argv[2], "wb");
    if (!output || fwrite(outBuffer, 1, written, output) != written) {
        if (output) {
            fclose(output);
        }
        free(outBuffer);
        return 9;
    }
    fclose(output);
    free(outBuffer);
    return 0;
}
]])
        local includeDirs = zstdPackage:get("sysincludedirs") or zstdPackage:get("includedirs") or {}
        local linkDirs = zstdPackage:get("linkdirs") or {}
        local links = zstdPackage:get("links") or {"zstd"}
        if type(includeDirs) == "string" then includeDirs = {includeDirs} end
        if type(linkDirs) == "string" then linkDirs = {linkDirs} end
        if type(links) == "string" then links = {links} end

        local compiler = os.host() == "windows" and (find_tool("clang-cl") or find_tool("cl") or find_tool("clang"))
                                                or (find_tool("clang") or find_tool("cc"))
        if not compiler then
            return false
        end
        local arguments = {}
        if compiler.name == "clang-cl" or compiler.name == "cl" then
            table.insert(arguments, "/nologo")
            table.insert(arguments, "/O2")
            table.insert(arguments, "/MT")
            for _, includeDirectory in ipairs(includeDirs) do
                table.insert(arguments, "/I" .. includeDirectory)
            end
            table.insert(arguments, sourcePath)
            table.insert(arguments, "/Fe:" .. executablePath)
            table.insert(arguments, "/link")
            for _, linkDirectory in ipairs(linkDirs) do
                table.insert(arguments, "/LIBPATH:" .. linkDirectory)
            end
            for _, linkName in ipairs(links) do
                table.insert(arguments, linkName:endswith(".lib") and linkName or (linkName .. ".lib"))
            end
        else
            table.insert(arguments, "-O2")
            for _, includeDirectory in ipairs(includeDirs) do
                table.insert(arguments, "-I" .. includeDirectory)
            end
            table.insert(arguments, sourcePath)
            for _, linkDirectory in ipairs(linkDirs) do
                table.insert(arguments, "-L" .. linkDirectory)
            end
            for _, linkName in ipairs(links) do
                table.insert(arguments, "-l" .. linkName)
            end
            table.insert(arguments, "-o")
            table.insert(arguments, executablePath)
        end
        local compiled = false
        try {
            function ()
                os.vrunv(compiler.program, arguments)
                compiled = os.isfile(executablePath)
            end
        }
        if not compiled then
            return false
        end
    end

    local succeeded = false
    try {
        function ()
            os.vrunv(executablePath, {rawBundlePath, compressedOutputPath, tostring(kCompressionLevel)})
            succeeded = os.isfile(compressedOutputPath)
        end
    }
    return succeeded
end

local function compressSolidPayload(target, rawBundlePath, compressedOutputPath, embeddedDirectory)
    local zstdTool = find_tool("zstd")
    if zstdTool then
        os.vrunv(zstdTool.program, {
            "-" .. tostring(kCompressionLevel),
            "-T1",
            "--check",
            "-q",
            "-f",
            rawBundlePath,
            "-o",
            compressedOutputPath,
        })
        return
    end
    if tryCompressWithPython(rawBundlePath, compressedOutputPath) then
        return
    end
    if tryCompressWithHostZstdPackage(target, rawBundlePath, compressedOutputPath, embeddedDirectory) then
        return
    end
    raise("Unable to zstd-compress embedded resource bundle: install 'zstd' CLI or Python 3.14+ (compression.zstd).")
end

local function buildRawFrameSlices(manifestEntries, totalUncompressedSizeBytes)
    if totalUncompressedSizeBytes <= kMultiFrameThresholdBytes then
        local chunks = {}
        local cursor = 0
        for _, entry in ipairs(manifestEntries) do
            if entry.offset > cursor then
                table.insert(chunks, string.rep("\0", entry.offset - cursor))
                cursor = entry.offset
            end
            local payloadBytes = readBinaryFile(entry.file)
            if #payloadBytes ~= entry.size then
                raise("Embedded resource file size changed while packing: " .. entry.file)
            end
            if entry.filterKind == "SecondOrderSixteenBitDeltaByteSplit" then
                payloadBytes = encodeSecondOrderSixteenBitDeltaByteSplit(payloadBytes)
            end
            table.insert(chunks, payloadBytes)
            cursor = cursor + #payloadBytes
        end
        return {table.concat(chunks)}
    end

    -- Partition large bundles (> 2 MiB) into standard concatenated RFC 8878 Zstandard frames so
    -- contiguous shader collections remain solid in one frame while independent byte planes and
    -- resource groups decompress concurrently across CPU cores at startup.
    local frameSlices = {}
    local pendingParts = {}
    local pendingBytes = 0
    local pendingPrefix = nil
    local cursor = 0

    local function flushPending()
        if pendingBytes > 0 then
            table.insert(frameSlices, table.concat(pendingParts))
            pendingParts = {}
            pendingBytes = 0
            pendingPrefix = nil
        end
    end

    for _, entry in ipairs(manifestEntries) do
        local padding = ""
        if entry.offset > cursor then
            padding = string.rep("\0", entry.offset - cursor)
            cursor = entry.offset
        end

        local payloadBytes = readBinaryFile(entry.file)
        if #payloadBytes ~= entry.size then
            raise("Embedded resource file size changed while packing: " .. entry.file)
        end

        if entry.filterKind == "SecondOrderSixteenBitDeltaByteSplit" then
            if #padding > 0 then
                table.insert(pendingParts, padding)
                pendingBytes = pendingBytes + #padding
            end
            flushPending()
            local encodedBytes = encodeSecondOrderSixteenBitDeltaByteSplit(payloadBytes)
            local halfBytes = #encodedBytes // 2
            table.insert(frameSlices, encodedBytes:sub(1, halfBytes))
            table.insert(frameSlices, encodedBytes:sub(halfBytes + 1))
        else
            local prefix = entry.key:match("^([^/]+)/") or ""
            if pendingPrefix ~= nil and prefix ~= pendingPrefix and
               (pendingPrefix == "shader" or prefix == "shader" or (pendingBytes + #padding + #payloadBytes) > kMultiFrameThresholdBytes) then
                flushPending()
            end
            if #padding > 0 then
                table.insert(pendingParts, padding)
                pendingBytes = pendingBytes + #padding
            end
            table.insert(pendingParts, payloadBytes)
            pendingBytes = pendingBytes + #payloadBytes
            pendingPrefix = prefix
        end
        cursor = cursor + entry.size
    end
    flushPending()
    return frameSlices
end

function generateEmbeddedResourceBundle(options)
    local sortedEntries = {}
    for _, entry in ipairs(options.entries or {}) do
        table.insert(sortedEntries, {
            key = entry.key,
            file = path.unix(path.absolute(entry.file)),
        })
    end
    table.sort(sortedEntries, function (left, right)
        return left.key < right.key
    end)

    local manifestEntries = {}
    local fingerprintParts = {
        kBundleFormatVersion,
        options.bundleName,
        options.namespaceName,
        options.headerInclude,
        options.lookupFunctionName,
        options.lookupReturnType,
        options.metricsFunctionName,
        options.metricsReturnType,
    }
    local currentOffset = 0
    local seenKeys = {}
    for _, entry in ipairs(sortedEntries) do
        if seenKeys[entry.key] then
            raise("Duplicate embedded resource key in " .. options.bundleName .. ": " .. entry.key)
        end
        seenKeys[entry.key] = true

        local paddingBytes = (kEntryAlignmentBytes - (currentOffset % kEntryAlignmentBytes)) % kEntryAlignmentBytes
        currentOffset = currentOffset + paddingBytes
        local fileSize = os.filesize(entry.file)
        local fileSha256 = hash.sha256(entry.file)
        local filterKind = selectFilterKind(entry.file, fileSize)
        table.insert(manifestEntries, {
            key = entry.key,
            file = entry.file,
            offset = currentOffset,
            size = fileSize,
            filterKind = filterKind,
            sha256 = fileSha256,
        })
        table.insert(fingerprintParts, string.format("%s|%s|%d|%d|%s", entry.key, filterKind, currentOffset, fileSize, fileSha256))
        currentOffset = currentOffset + fileSize
    end
    local totalUncompressedSizeBytes = currentOffset
    local bundleSourceSha256 = hash.sha256(bytes(table.concat(fingerprintParts, "\n")))

    local embeddedOutputPath = options.embeddedOutputPath
    local compressedOutputPath = options.compressedOutputPath
    local embeddedDirectory = path.directory(embeddedOutputPath)
    os.mkdir(embeddedDirectory)
    os.mkdir(path.directory(compressedOutputPath))

    local existingCpp = os.isfile(embeddedOutputPath) and io.readfile(embeddedOutputPath) or nil
    if existingCpp and os.isfile(compressedOutputPath) then
        local existingCompressedSha256 = hash.sha256(compressedOutputPath)
        local expectedSourceMarker = "// bundle-source-sha256=" .. bundleSourceSha256 .. "\n"
        local expectedCompressedMarker = "// bundle-compressed-sha256=" .. existingCompressedSha256 .. "\n"
        if existingCpp:find(expectedSourceMarker, 1, true) and existingCpp:find(expectedCompressedMarker, 1, true) then
            return
        end
    end

    local compressedTempPath = compressedOutputPath .. ".zst.tmp"
    local tempFilesToClean = {}
    local frameCount = 1
    try {
        function ()
            local frameSlices = buildRawFrameSlices(manifestEntries, totalUncompressedSizeBytes)
            frameCount = #frameSlices
            local compressedFrames = {}
            for frameIndex, framePayload in ipairs(frameSlices) do
                local frameRawPath = string.format("%s.frame%d.raw.tmp", compressedOutputPath, frameIndex)
                local frameZstPath = string.format("%s.frame%d.zst.tmp", compressedOutputPath, frameIndex)
                table.insert(tempFilesToClean, frameRawPath)
                table.insert(tempFilesToClean, frameZstPath)
                writeBinaryFile(frameRawPath, framePayload)
                compressSolidPayload(options.target, frameRawPath, frameZstPath, embeddedDirectory)
                table.insert(compressedFrames, readBinaryFile(frameZstPath))
            end
            writeBinaryFile(compressedTempPath, table.concat(compressedFrames))
        end,
        finally {
            function ()
                for _, tempPath in ipairs(tempFilesToClean) do
                    os.tryrm(tempPath)
                end
            end
        }
    }

    local newCompressedSha256 = hash.sha256(compressedTempPath)
    local existingCompressedSha256 = os.isfile(compressedOutputPath) and hash.sha256(compressedOutputPath) or nil
    if existingCompressedSha256 ~= newCompressedSha256 then
        writeBinaryFile(compressedOutputPath, readBinaryFile(compressedTempPath))
    end
    os.tryrm(compressedTempPath)

    local compressedByteCount = os.filesize(compressedOutputPath)
    local savedPercent = totalUncompressedSizeBytes > 0
        and (100.0 * (1.0 - (compressedByteCount / totalUncompressedSizeBytes)))
        or 0.0
    print(string.format("[embed-zstd] %s: %d entries (%d frame%s) | %d -> %d bytes (%.1f%% saved)",
        options.bundleName, #manifestEntries, frameCount, frameCount == 1 and "" or "s",
        totalUncompressedSizeBytes, compressedByteCount, savedPercent))

    local compressedUnixPath = path.unix(path.absolute(compressedOutputPath))
    local needsViewConversion = (options.lookupReturnType == "ApplicationResourceView")
    local lines = {
        "// Auto-generated by " .. options.generatorLabel .. " - DO NOT EDIT.",
        "// bundle-source-sha256=" .. bundleSourceSha256,
        "// bundle-compressed-sha256=" .. newCompressedSha256,
        string.format("#include \"%s\"", options.headerInclude),
        "#include \"resource/service/EmbeddedResourceBundle.hpp\"",
        "#include \"string-identifier/fn/StringIdentifierOperations.hpp\"",
        "#if defined(__clang__)",
        "#pragma clang diagnostic push",
        "#pragma clang diagnostic ignored \"-Wc23-extensions\"",
        "#endif",
        string.format("namespace %s {", options.namespaceName),
        "namespace {",
        string.format("alignas(16) constexpr std::uint8_t compressedResourceBundleBytes[] = {\n#embed \"%s\"\n};", compressedUnixPath),
        "constexpr derivean::terrain::EmbeddedResourceManifestEntry embeddedResourceManifestEntries[] = {",
    }
    for _, entry in ipairs(manifestEntries) do
        table.insert(lines, string.format(
            "    {\"%s\", %dULL, %dULL, derivean::terrain::EmbeddedResourceFilterKind::%s, derivean::engine::stringIdentifier::makeCompileTimeStringIdentifier(\"%s\")},",
            entry.key, entry.offset, entry.size, entry.filterKind, entry.key))
    end
    table.insert(lines, "};")
    table.insert(lines, "const derivean::terrain::EmbeddedResourceBundle& embeddedResourceBundle() noexcept {")
    table.insert(lines, "    static const derivean::terrain::EmbeddedResourceBundle bundle(derivean::terrain::EmbeddedResourceBundleDescriptor{")
    table.insert(lines, string.format("        .bundleName = \"%s\",", options.bundleName))
    table.insert(lines, "        .compressedBytes = compressedResourceBundleBytes,")
    table.insert(lines, string.format("        .totalUncompressedSizeBytes = %dULL,", totalUncompressedSizeBytes))
    table.insert(lines, "        .manifestEntries = embeddedResourceManifestEntries,")
    table.insert(lines, "    });")
    table.insert(lines, "    return bundle;")
    table.insert(lines, "}")
    table.insert(lines, "} // namespace")
    if needsViewConversion then
        table.insert(lines, string.format("%s %s(std::string_view resourcePath) noexcept {", options.lookupReturnType, options.lookupFunctionName))
        table.insert(lines, "    const derivean::terrain::EmbeddedResourceView resourceView = embeddedResourceBundle().findResource(resourcePath);")
        table.insert(lines, "    return ApplicationResourceView{resourceView.dataPointer, resourceView.byteCount};")
        table.insert(lines, "}")
        table.insert(lines, string.format("%s %sByIdentifier(derivean::engine::stringIdentifier::StringIdentifier resourceIdentifier) noexcept {", options.lookupReturnType, options.lookupFunctionName))
        table.insert(lines, "    const derivean::terrain::EmbeddedResourceView resourceView = embeddedResourceBundle().findResourceByIdentifier(resourceIdentifier);")
        table.insert(lines, "    return ApplicationResourceView{resourceView.dataPointer, resourceView.byteCount};")
        table.insert(lines, "}")
    else
        table.insert(lines, string.format("%s %s(std::string_view resourcePath) noexcept {", options.lookupReturnType, options.lookupFunctionName))
        table.insert(lines, "    return embeddedResourceBundle().findResource(resourcePath);")
        table.insert(lines, "}")
        table.insert(lines, string.format("%s %sByIdentifier(derivean::engine::stringIdentifier::StringIdentifier resourceIdentifier) noexcept {", options.lookupReturnType, options.lookupFunctionName))
        table.insert(lines, "    return embeddedResourceBundle().findResourceByIdentifier(resourceIdentifier);")
        table.insert(lines, "}")
    end
    table.insert(lines, string.format("%s %s() noexcept {", options.metricsReturnType, options.metricsFunctionName))
    table.insert(lines, "    return embeddedResourceBundle().metrics();")
    table.insert(lines, "}")
    table.insert(lines, string.format("} // namespace %s", options.namespaceName))
    table.insert(lines, "#if defined(__clang__)")
    table.insert(lines, "#pragma clang diagnostic pop")
    table.insert(lines, "#endif")

    local generatedContent = table.concat(lines, "\n") .. "\n"
    if existingCpp ~= generatedContent then
        io.writefile(embeddedOutputPath, generatedContent)
    end
end
