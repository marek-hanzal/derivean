#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <span>
#include <vector>

// Minimal dependency-free PNG writer implementing RFC 1950 (ZLIB), RFC 1951 (uncompressed DEFLATE stored blocks), and
// ISO/IEC 15948 / W3C PNG framing (CRC-32, Adler-32, IHDR/IDAT/IEND) for diagnostic autopsy maps (docs/credits.md).
namespace derivean::engine::test::planetaryAutopsy {
namespace detail {

[[nodiscard]] inline std::uint32_t computeCyclicRedundancyCheck32(std::span<const std::uint8_t> bytes) noexcept {
    std::uint32_t state = 0xFFFFFFFFU;
    for (const std::uint8_t byte : bytes) {
        state ^= static_cast<std::uint32_t>(byte);
        for (int bitIndex = 0; bitIndex < 8; ++bitIndex) {
            const std::uint32_t mask = static_cast<std::uint32_t>(-(static_cast<std::int32_t>(state & 1U)));
            state = (state >> 1U) ^ (0xEDB88320U & mask);
        }
    }
    return ~state;
}

[[nodiscard]] inline std::uint32_t computeAdler32(std::span<const std::uint8_t> bytes) noexcept {
    constexpr std::uint32_t modulus = 65521U;
    std::uint32_t lowSum = 1U;
    std::uint32_t highSum = 0U;
    for (const std::uint8_t byte : bytes) {
        lowSum = (lowSum + static_cast<std::uint32_t>(byte)) % modulus;
        highSum = (highSum + lowSum) % modulus;
    }
    return (highSum << 16U) | lowSum;
}

inline void appendBigEndianUnsignedInteger32(std::vector<std::uint8_t>& outputBytes, std::uint32_t value) {
    outputBytes.push_back(static_cast<std::uint8_t>((value >> 24U) & 0xFFU));
    outputBytes.push_back(static_cast<std::uint8_t>((value >> 16U) & 0xFFU));
    outputBytes.push_back(static_cast<std::uint8_t>((value >> 8U) & 0xFFU));
    outputBytes.push_back(static_cast<std::uint8_t>(value & 0xFFU));
}

inline void appendPortableNetworkGraphicsChunk(std::vector<std::uint8_t>& outputBytes,
                                               std::array<std::uint8_t, 4U> chunkType,
                                               std::span<const std::uint8_t> payload) {
    appendBigEndianUnsignedInteger32(outputBytes, static_cast<std::uint32_t>(payload.size()));
    const std::size_t typeOffset = outputBytes.size();
    outputBytes.insert(outputBytes.end(), chunkType.begin(), chunkType.end());
    outputBytes.insert(outputBytes.end(), payload.begin(), payload.end());
    const std::uint32_t checksum = computeCyclicRedundancyCheck32(
        std::span<const std::uint8_t>(outputBytes.data() + typeOffset, outputBytes.size() - typeOffset));
    appendBigEndianUnsignedInteger32(outputBytes, checksum);
}

[[nodiscard]] inline bool writeUncompressedPortableNetworkGraphics(const std::filesystem::path& outputPath,
                                                                   std::uint32_t widthPixels,
                                                                   std::uint32_t heightPixels, std::uint8_t colorType,
                                                                   std::uint32_t bytesPerPixel,
                                                                   std::span<const std::uint8_t> pixelBytes) {
    const std::size_t rowByteCount = static_cast<std::size_t>(widthPixels) * bytesPerPixel;
    if (widthPixels == 0U || heightPixels == 0U || pixelBytes.size() != rowByteCount * heightPixels) {
        return false;
    }

    // Build filtered scanlines (filter byte 0 = None per row).
    std::vector<std::uint8_t> rawScanlines;
    rawScanlines.reserve((rowByteCount + 1U) * heightPixels);
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        rawScanlines.push_back(0U);
        const std::size_t rowOffset = static_cast<std::size_t>(rowIndex) * rowByteCount;
        rawScanlines.insert(rawScanlines.end(), pixelBytes.begin() + static_cast<std::ptrdiff_t>(rowOffset),
                            pixelBytes.begin() + static_cast<std::ptrdiff_t>(rowOffset + rowByteCount));
    }

    // Wrap raw scanlines in RFC 1950 zlib stream with RFC 1951 uncompressed stored blocks (max 65,535 bytes each).
    std::vector<std::uint8_t> zlibStream;
    zlibStream.reserve(rawScanlines.size() + (rawScanlines.size() / 65535U + 2U) * 5U + 6U);
    zlibStream.push_back(0x78U);
    zlibStream.push_back(0x01U);
    std::size_t cursor = 0U;
    while (cursor < rawScanlines.size()) {
        const std::size_t remaining = rawScanlines.size() - cursor;
        const std::uint32_t blockLength = static_cast<std::uint32_t>(remaining > 65535U ? 65535U : remaining);
        const bool isFinalBlock = (cursor + blockLength) >= rawScanlines.size();
        zlibStream.push_back(isFinalBlock ? 0x01U : 0x00U);
        zlibStream.push_back(static_cast<std::uint8_t>(blockLength & 0xFFU));
        zlibStream.push_back(static_cast<std::uint8_t>((blockLength >> 8U) & 0xFFU));
        const std::uint32_t invertedLength = (~blockLength) & 0xFFFFU;
        zlibStream.push_back(static_cast<std::uint8_t>(invertedLength & 0xFFU));
        zlibStream.push_back(static_cast<std::uint8_t>((invertedLength >> 8U) & 0xFFU));
        zlibStream.insert(zlibStream.end(), rawScanlines.begin() + static_cast<std::ptrdiff_t>(cursor),
                          rawScanlines.begin() + static_cast<std::ptrdiff_t>(cursor + blockLength));
        cursor += blockLength;
    }
    appendBigEndianUnsignedInteger32(zlibStream, computeAdler32(rawScanlines));

    std::vector<std::uint8_t> fileBytes;
    fileBytes.reserve(zlibStream.size() + 64U);
    const std::array<std::uint8_t, 8U> signature{137U, 80U, 78U, 71U, 13U, 10U, 26U, 10U};
    fileBytes.insert(fileBytes.end(), signature.begin(), signature.end());

    std::vector<std::uint8_t> headerPayload;
    headerPayload.reserve(13U);
    appendBigEndianUnsignedInteger32(headerPayload, widthPixels);
    appendBigEndianUnsignedInteger32(headerPayload, heightPixels);
    headerPayload.push_back(8U);        // 8-bit sample depth
    headerPayload.push_back(colorType); // 0 = Grayscale, 2 = Truecolor
    headerPayload.push_back(0U);        // Deflate compression
    headerPayload.push_back(0U);        // Adaptive filtering
    headerPayload.push_back(0U);        // Non-interlaced
    appendPortableNetworkGraphicsChunk(fileBytes, {'I', 'H', 'D', 'R'}, headerPayload);
    appendPortableNetworkGraphicsChunk(fileBytes, {'I', 'D', 'A', 'T'}, zlibStream);
    appendPortableNetworkGraphicsChunk(fileBytes, {'I', 'E', 'N', 'D'}, {});

    std::filesystem::create_directories(outputPath.parent_path());
    std::ofstream outputStream(outputPath, std::ios::binary | std::ios::trunc);
    if (!outputStream) {
        return false;
    }
    outputStream.write(reinterpret_cast<const char*>(fileBytes.data()), static_cast<std::streamsize>(fileBytes.size()));
    return outputStream.good();
}

} // namespace detail

// Writes a pure single-channel 8-bit grayscale PNG (zero color/vegetation/water channels).
[[nodiscard]] inline bool writeGrayscalePortableNetworkGraphics(const std::filesystem::path& outputPath,
                                                                std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                                std::span<const std::uint8_t> grayscalePixels) {
    return detail::writeUncompressedPortableNetworkGraphics(outputPath, widthPixels, heightPixels, 0U, 1U,
                                                            grayscalePixels);
}

// Writes an 8-bit 3-channel color PNG (red, green, blue packed per pixel).
[[nodiscard]] inline bool writeColorPortableNetworkGraphics(const std::filesystem::path& outputPath,
                                                            std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                            std::span<const std::uint8_t> colorPixels) {
    return detail::writeUncompressedPortableNetworkGraphics(outputPath, widthPixels, heightPixels, 2U, 3U, colorPixels);
}

} // namespace derivean::engine::test::planetaryAutopsy
