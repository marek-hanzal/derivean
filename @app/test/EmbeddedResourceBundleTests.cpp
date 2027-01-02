// Cohesive embedded resource bundle verification suite (305 lines): verifies decompression latency,
// alignment, payload headers, StringIdentifier/path lookup parity, filter round-trip, corruption & collision rejection,
// and concurrency.
#include "GpuContractTests.hpp"

#include "resource/fn/ApplicationResources.hpp"
#include "resource/fn/DecodeSixteenBitDeltaFilter.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "resource/fn/EmbeddedTerrainResources.hpp"
#include "resource/service/EmbeddedResourceBundle.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <latch>
#include <string_view>
#include <thread>
#include <vector>
#include <zstd.h>

namespace derivean::application::test {
namespace {

constexpr double maximumAllowedDecompressionMilliseconds = 15.0;

[[nodiscard]] bool isSixteenByteAligned(const std::uint8_t* dataPointer) noexcept {
    return dataPointer != nullptr && (reinterpret_cast<std::uintptr_t>(dataPointer) % 16U) == 0U;
}

[[nodiscard]] std::vector<std::uint8_t> encodeSecondOrderSixteenBitDeltaByteSplitForTest(
    const std::vector<std::uint16_t>& samples) {
    const std::size_t elementCount = samples.size();
    std::vector<std::uint8_t> encoded(elementCount * 2U, 0U);
    std::uint32_t previousFirst = 0U;
    std::uint32_t previousSecond = 0U;
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        const std::uint32_t sampleValue = samples[elementIndex];
        const std::uint32_t predictedValue = (2U * previousFirst - previousSecond) & 0xFFFFU;
        const std::uint32_t residualUnsigned = (sampleValue - predictedValue) & 0xFFFFU;
        const std::uint32_t signMask = ((residualUnsigned & 0x8000U) != 0U) ? 0xFFFFU : 0U;
        const std::uint32_t zigzagValue = ((residualUnsigned << 1U) ^ signMask) & 0xFFFFU;
        encoded[elementIndex] = static_cast<std::uint8_t>(zigzagValue & 0xFFU);
        encoded[elementCount + elementIndex] = static_cast<std::uint8_t>((zigzagValue >> 8U) & 0xFFU);
        previousSecond = previousFirst;
        previousFirst = sampleValue;
    }
    return encoded;
}

[[nodiscard]] bool verifySixteenBitFilterRoundTrip() {
    std::vector<std::uint16_t> samples{
        0x0000U, 0x0001U, 0x7FFFU, 0x8000U, 0xFFFFU, 0x4752U, 0x473DU, 0x4728U, 0xC814U, 0x0000U, 0xFFFFU, 0x1234U,
    };
    for (std::uint32_t index = 0U; index < 256U; ++index) {
        samples.push_back(static_cast<std::uint16_t>((index * 137U + index * index) & 0xFFFFU));
    }

    std::vector<std::uint8_t> expectedRawBytes(samples.size() * 2U, 0U);
    for (std::size_t index = 0U; index < samples.size(); ++index) {
        const std::uint32_t sampleValue = samples[index];
        expectedRawBytes[index * 2U] = static_cast<std::uint8_t>(sampleValue & 0xFFU);
        expectedRawBytes[index * 2U + 1U] = static_cast<std::uint8_t>((sampleValue >> 8U) & 0xFFU);
    }

    const std::vector<std::uint8_t> encodedBytes = encodeSecondOrderSixteenBitDeltaByteSplitForTest(samples);
    std::vector<std::uint8_t> decodedBytes(expectedRawBytes.size(), 0U);
    if (!terrain::decodeSecondOrderSixteenBitDeltaByteSplit(encodedBytes, decodedBytes) ||
        decodedBytes != expectedRawBytes) {
        std::fprintf(stderr, "[embedded-resources] Sixteen-bit delta byte-split round-trip failed.\n");
        return false;
    }

    const std::array<std::uint8_t, 3U> oddInput{1U, 2U, 3U};
    std::array<std::uint8_t, 3U> oddOutput{};
    if (terrain::decodeSecondOrderSixteenBitDeltaByteSplit(oddInput, oddOutput)) {
        std::fprintf(stderr, "[embedded-resources] Odd byte size was unexpectedly accepted.\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyCorruptedBundleRejection() {
    static constexpr std::array<std::uint8_t, 4U> invalidFrameBytes{0xDEU, 0xADU, 0xBEU, 0xEFU};
    static constexpr std::array<terrain::EmbeddedResourceManifestEntry, 1U> manifestEntries{{
        {"broken/entry.bin", 0U, 16U, terrain::EmbeddedResourceFilterKind::None},
    }};
    const terrain::EmbeddedResourceBundle corruptedBundle(terrain::EmbeddedResourceBundleDescriptor{
        .bundleName = "CorruptedTestBundle",
        .compressedBytes = invalidFrameBytes,
        .totalUncompressedSizeBytes = 16U,
        .manifestEntries = manifestEntries,
    });
    const terrain::EmbeddedResourceBundleMetrics bundleMetrics = corruptedBundle.metrics();
    const terrain::EmbeddedResourceView missingView = corruptedBundle.findResource("broken/entry.bin");
    return !bundleMetrics.decompressionSucceeded && missingView.isEmpty();
}

[[nodiscard]] bool verifyDuplicateIdentifierBundleRejection() {
    const std::string_view payload = "duplicate-identifier-test-payload";
    std::vector<std::uint8_t> compressedBytes(ZSTD_compressBound(payload.size()), 0U);
    const std::size_t compressedSize =
        ZSTD_compress(compressedBytes.data(), compressedBytes.size(), payload.data(), payload.size(), 3);
    if (ZSTD_isError(compressedSize) != 0U) {
        std::fprintf(stderr, "[embedded-resources] Failed to compress duplicate-identifier test fixture.\n");
        return false;
    }
    compressedBytes.resize(compressedSize);
    constexpr engine::stringIdentifier::StringIdentifier collidingIdentifier =
        engine::stringIdentifier::makeCompileTimeStringIdentifier("collision-slot");
    const std::array<terrain::EmbeddedResourceManifestEntry, 2U> collidingEntries{{
        {"first/entry.bin", 0U, payload.size(), terrain::EmbeddedResourceFilterKind::None, collidingIdentifier},
        {"second/entry.bin", 0U, payload.size(), terrain::EmbeddedResourceFilterKind::None, collidingIdentifier},
    }};
    const terrain::EmbeddedResourceBundle collidingBundle(terrain::EmbeddedResourceBundleDescriptor{
        .bundleName = "CollidingIdentifierTestBundle",
        .compressedBytes = compressedBytes,
        .totalUncompressedSizeBytes = payload.size(),
        .manifestEntries = collidingEntries,
    });
    const terrain::EmbeddedResourceBundleMetrics bundleMetrics = collidingBundle.metrics();
    return !bundleMetrics.decompressionSucceeded &&
           collidingBundle.findResourceByIdentifier(collidingIdentifier).isEmpty() &&
           collidingBundle.findResource("first/entry.bin").isEmpty();
}

[[nodiscard]] bool verifyConcurrentBundleLookup() {
    const std::string_view firstPayload = "alpha-shader-payload-0123456789";
    const std::string_view secondPayload = "beta-interface-payload-9876543210";
    constexpr std::size_t secondOffset = 32U;
    std::vector<std::uint8_t> solidPayload(secondOffset + secondPayload.size(), 0U);
    std::memcpy(solidPayload.data(), firstPayload.data(), firstPayload.size());
    std::memcpy(solidPayload.data() + secondOffset, secondPayload.data(), secondPayload.size());

    std::vector<std::uint8_t> firstCompressedFrame(ZSTD_compressBound(secondOffset), 0U);
    const std::size_t firstCompressedSize =
        ZSTD_compress(firstCompressedFrame.data(), firstCompressedFrame.size(), solidPayload.data(), secondOffset, 3);
    std::vector<std::uint8_t> secondCompressedFrame(ZSTD_compressBound(secondPayload.size()), 0U);
    const std::size_t secondCompressedSize = ZSTD_compress(secondCompressedFrame.data(), secondCompressedFrame.size(),
                                                           solidPayload.data() + secondOffset, secondPayload.size(), 3);
    if (ZSTD_isError(firstCompressedSize) != 0U || ZSTD_isError(secondCompressedSize) != 0U) {
        std::fprintf(stderr, "[embedded-resources] Failed to build concatenated zstd test frames.\n");
        return false;
    }
    std::vector<std::uint8_t> compressedBytes;
    compressedBytes.reserve(firstCompressedSize + secondCompressedSize);
    compressedBytes.insert(compressedBytes.end(), firstCompressedFrame.begin(),
                           firstCompressedFrame.begin() + static_cast<std::ptrdiff_t>(firstCompressedSize));
    compressedBytes.insert(compressedBytes.end(), secondCompressedFrame.begin(),
                           secondCompressedFrame.begin() + static_cast<std::ptrdiff_t>(secondCompressedSize));

    const std::array<terrain::EmbeddedResourceManifestEntry, 2U> manifestEntries{{
        {"alpha.bin", 0U, firstPayload.size(), terrain::EmbeddedResourceFilterKind::None},
        {"beta.bin", secondOffset, secondPayload.size(), terrain::EmbeddedResourceFilterKind::None},
    }};
    const terrain::EmbeddedResourceBundle concurrentBundle(terrain::EmbeddedResourceBundleDescriptor{
        .bundleName = "ConcurrentTestBundle",
        .compressedBytes = compressedBytes,
        .totalUncompressedSizeBytes = solidPayload.size(),
        .manifestEntries = manifestEntries,
    });

    constexpr std::size_t workerCount = 4U;
    std::latch startGate(static_cast<std::ptrdiff_t>(workerCount));
    std::atomic_bool allWorkersMatched{true};
    std::vector<std::thread> workers;
    workers.reserve(workerCount);
    for (std::size_t workerIndex = 0U; workerIndex < workerCount; ++workerIndex) {
        workers.emplace_back([&]() {
            startGate.arrive_and_wait();
            constexpr engine::stringIdentifier::StringIdentifier alphaIdentifier =
                engine::stringIdentifier::makeCompileTimeStringIdentifier("alpha.bin");
            constexpr engine::stringIdentifier::StringIdentifier betaIdentifier =
                engine::stringIdentifier::makeCompileTimeStringIdentifier("beta.bin");
            const terrain::EmbeddedResourceView alphaView = concurrentBundle.findResource("alpha.bin");
            const terrain::EmbeddedResourceView alphaByIdentifierView =
                concurrentBundle.findResourceByIdentifier(alphaIdentifier);
            const std::span<const std::byte> betaBytes = concurrentBundle.findResourceBytes("beta.bin");
            const std::span<const std::byte> betaByIdentifierBytes =
                concurrentBundle.findResourceBytesByIdentifier(betaIdentifier);
            const bool alphaOk = !alphaView.isEmpty() && alphaByIdentifierView.dataPointer == alphaView.dataPointer &&
                                 alphaByIdentifierView.byteCount == alphaView.byteCount &&
                                 isSixteenByteAligned(alphaView.dataPointer) &&
                                 alphaView.byteCount == firstPayload.size() &&
                                 std::memcmp(alphaView.dataPointer, firstPayload.data(), firstPayload.size()) == 0;
            const bool betaOk = betaBytes.size() == secondPayload.size() &&
                                betaByIdentifierBytes.data() == betaBytes.data() &&
                                betaByIdentifierBytes.size() == betaBytes.size() &&
                                std::memcmp(betaBytes.data(), secondPayload.data(), secondPayload.size()) == 0;
            if (!alphaOk || !betaOk || !concurrentBundle.findResource("missing.bin").isEmpty() ||
                !concurrentBundle
                     .findResourceByIdentifier(engine::stringIdentifier::makeCompileTimeStringIdentifier("missing.bin"))
                     .isEmpty()) {
                allWorkersMatched.store(false, std::memory_order_relaxed);
            }
        });
    }
    for (std::thread& worker : workers) {
        worker.join();
    }
    return allWorkersMatched.load(std::memory_order_relaxed) && concurrentBundle.metrics().decompressionSucceeded;
}

} // namespace

bool verifyEmbeddedResourceBundles(render::device::GraphicsDevice&) {
    const terrain::EmbeddedResourceBundleMetrics terrainMetrics = terrain::embeddedTerrainResourceBundleMetrics();
    const terrain::EmbeddedResourceBundleMetrics renderMetrics = render::embeddedRenderResourceBundleMetrics();
    const terrain::EmbeddedResourceBundleMetrics applicationMetrics = application::applicationResourceBundleMetrics();
    const double totalDecompressionMilliseconds = terrainMetrics.decompressionMilliseconds +
                                                  renderMetrics.decompressionMilliseconds +
                                                  applicationMetrics.decompressionMilliseconds;

    std::printf("[embedded-resources] TerrainResources: entries=%zu compressed=%zu uncompressed=%zu decomp=%.3f ms | "
                "RenderResources: entries=%zu compressed=%zu uncompressed=%zu decomp=%.3f ms | "
                "ApplicationResources: entries=%zu compressed=%zu uncompressed=%zu decomp=%.3f ms | total=%.3f ms\n",
                terrainMetrics.entryCount, terrainMetrics.compressedByteCount, terrainMetrics.uncompressedByteCount,
                terrainMetrics.decompressionMilliseconds, renderMetrics.entryCount, renderMetrics.compressedByteCount,
                renderMetrics.uncompressedByteCount, renderMetrics.decompressionMilliseconds,
                applicationMetrics.entryCount, applicationMetrics.compressedByteCount,
                applicationMetrics.uncompressedByteCount, applicationMetrics.decompressionMilliseconds,
                totalDecompressionMilliseconds);

    if (!terrainMetrics.decompressionSucceeded || !renderMetrics.decompressionSucceeded ||
        !applicationMetrics.decompressionSucceeded) {
        std::fprintf(stderr, "[embedded-resources] Bundle decompression failed.\n");
        return false;
    }
    if (totalDecompressionMilliseconds >= maximumAllowedDecompressionMilliseconds) {
        std::fprintf(stderr, "[embedded-resources] Decompression latency %.3f ms exceeded limit %.1f ms.\n",
                     totalDecompressionMilliseconds, maximumAllowedDecompressionMilliseconds);
        return false;
    }

    const terrain::EmbeddedResourceView terrainBakeShader =
        terrain::findEmbeddedTerrainResource("shader/sparse-sdf/BakeSparseSdfBricks.comp");
    const terrain::EmbeddedResourceView terrainBakeShaderByIdentifier =
        terrain::findEmbeddedTerrainResourceByIdentifier(
            engine::stringIdentifier::makeCompileTimeStringIdentifier("shader/sparse-sdf/BakeSparseSdfBricks.comp"));
    const terrain::EmbeddedResourceView overlayVertexShader =
        render::findEmbeddedRenderResource("shader/ui/InterfaceOverlay.vert");
    const terrain::EmbeddedResourceView overlayVertexShaderByIdentifier =
        render::findEmbeddedRenderResourceByIdentifier(
            engine::stringIdentifier::makeCompileTimeStringIdentifier("shader/ui/InterfaceOverlay.vert"));
    const terrain::EmbeddedResourceView interFont = render::findEmbeddedRenderResource("fonts/Inter.ttf");
    const terrain::EmbeddedResourceView moonTexture = render::findEmbeddedRenderResource("image/space/moon.webp");
    const ApplicationResourceView desktopMarkup = findApplicationResource("ui/desktop.rml");
    const ApplicationResourceView desktopMarkupByIdentifier = findApplicationResourceByIdentifier(
        engine::stringIdentifier::makeCompileTimeStringIdentifier("ui/desktop.rml"));
    const ApplicationResourceView desktopStylesheet = findApplicationResource("ui/desktop.rcss");

    if (terrainBakeShader.isEmpty() || terrainBakeShaderByIdentifier.dataPointer != terrainBakeShader.dataPointer ||
        terrainBakeShaderByIdentifier.byteCount != terrainBakeShader.byteCount ||
        !isSixteenByteAligned(terrainBakeShader.dataPointer) || overlayVertexShader.isEmpty() ||
        overlayVertexShaderByIdentifier.dataPointer != overlayVertexShader.dataPointer ||
        overlayVertexShaderByIdentifier.byteCount != overlayVertexShader.byteCount ||
        !isSixteenByteAligned(overlayVertexShader.dataPointer) || interFont.isEmpty() ||
        !isSixteenByteAligned(interFont.dataPointer) || moonTexture.isEmpty() ||
        !isSixteenByteAligned(moonTexture.dataPointer) || desktopMarkup.isEmpty() ||
        desktopMarkupByIdentifier.dataPointer != desktopMarkup.dataPointer ||
        desktopMarkupByIdentifier.byteCount != desktopMarkup.byteCount ||
        !isSixteenByteAligned(desktopMarkup.dataPointer) || desktopStylesheet.isEmpty() ||
        !isSixteenByteAligned(desktopStylesheet.dataPointer)) {
        std::fprintf(stderr, "[embedded-resources] Expected embedded resource missing, wrong size, or unaligned.\n");
        return false;
    }

#if defined(__APPLE__)
    const bool shaderHeaderValid =
        overlayVertexShader.byteCount >= 4U && std::memcmp(overlayVertexShader.dataPointer, "MTLB", 4U) == 0 &&
        terrainBakeShader.byteCount >= 4U && std::memcmp(terrainBakeShader.dataPointer, "MTLB", 4U) == 0;
#else
    const bool shaderHeaderValid =
        overlayVertexShader.byteCount >= 4U && std::memcmp(overlayVertexShader.dataPointer, "DXBC", 4U) == 0 &&
        terrainBakeShader.byteCount >= 4U && std::memcmp(terrainBakeShader.dataPointer, "DXBC", 4U) == 0;
#endif
    const bool webpHeaderValid = moonTexture.byteCount >= 12U &&
                                 std::memcmp(moonTexture.dataPointer, "RIFF", 4U) == 0 &&
                                 std::memcmp(moonTexture.dataPointer + 8U, "WEBP", 4U) == 0;
    const bool missingRejected =
        terrain::findEmbeddedTerrainResource("shader/does-not-exist.comp").isEmpty() &&
        terrain::findEmbeddedTerrainResourceByIdentifier(
            engine::stringIdentifier::makeCompileTimeStringIdentifier("shader/does-not-exist.comp"))
            .isEmpty() &&
        render::findEmbeddedRenderResource("shader/does-not-exist.vert").isEmpty() &&
        render::findEmbeddedRenderResourceByIdentifier(
            engine::stringIdentifier::makeCompileTimeStringIdentifier("shader/does-not-exist.vert"))
            .isEmpty() &&
        findApplicationResource("ui/does-not-exist.rml").isEmpty() &&
        findApplicationResourceByIdentifier(
            engine::stringIdentifier::makeCompileTimeStringIdentifier("ui/does-not-exist.rml"))
            .isEmpty();

    if (!shaderHeaderValid || !webpHeaderValid || !missingRejected) {
        std::fprintf(stderr, "[embedded-resources] Payload header or missing-entry contract check failed.\n");
        return false;
    }

    return verifySixteenBitFilterRoundTrip() && verifyCorruptedBundleRejection() &&
           verifyDuplicateIdentifierBundleRejection() && verifyConcurrentBundleLookup();
}

} // namespace derivean::application::test
