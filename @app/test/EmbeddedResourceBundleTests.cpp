#include "GpuContractTests.hpp"

#include "resource/fn/ApplicationResources.hpp"
#include "resource/fn/DecodeSixteenBitDeltaFilter.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "resource/service/EmbeddedResourceBundle.hpp"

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
constexpr std::size_t expectedCoronaVolumeByteCount = 6'291'456U;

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
    if (!render::decodeSecondOrderSixteenBitDeltaByteSplit(encodedBytes, decodedBytes) ||
        decodedBytes != expectedRawBytes) {
        std::fprintf(stderr, "[embedded-resources] Sixteen-bit delta byte-split round-trip failed.\n");
        return false;
    }

    const std::array<std::uint8_t, 3U> oddInput{1U, 2U, 3U};
    std::array<std::uint8_t, 3U> oddOutput{};
    if (render::decodeSecondOrderSixteenBitDeltaByteSplit(oddInput, oddOutput)) {
        std::fprintf(stderr, "[embedded-resources] Odd byte size was unexpectedly accepted.\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyCorruptedBundleRejection() {
    static constexpr std::array<std::uint8_t, 4U> invalidFrameBytes{0xDEU, 0xADU, 0xBEU, 0xEFU};
    static constexpr std::array<render::EmbeddedResourceManifestEntry, 1U> manifestEntries{{
        {"broken/entry.bin", 0U, 16U, render::EmbeddedResourceFilterKind::None},
    }};
    const render::EmbeddedResourceBundle corruptedBundle(render::EmbeddedResourceBundleDescriptor{
        .bundleName = "CorruptedTestBundle",
        .compressedBytes = invalidFrameBytes,
        .totalUncompressedSizeBytes = 16U,
        .manifestEntries = manifestEntries,
    });
    const render::EmbeddedResourceBundleMetrics bundleMetrics = corruptedBundle.metrics();
    const render::EmbeddedResourceView missingView = corruptedBundle.findResource("broken/entry.bin");
    return !bundleMetrics.decompressionSucceeded && missingView.isEmpty();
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

    const std::array<render::EmbeddedResourceManifestEntry, 2U> manifestEntries{{
        {"alpha.bin", 0U, firstPayload.size(), render::EmbeddedResourceFilterKind::None},
        {"beta.bin", secondOffset, secondPayload.size(), render::EmbeddedResourceFilterKind::None},
    }};
    const render::EmbeddedResourceBundle concurrentBundle(render::EmbeddedResourceBundleDescriptor{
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
            const render::EmbeddedResourceView alphaView = concurrentBundle.findResource("alpha.bin");
            const std::span<const std::byte> betaBytes = concurrentBundle.findResourceBytes("beta.bin");
            const bool alphaOk = !alphaView.isEmpty() && isSixteenByteAligned(alphaView.dataPointer) &&
                                 alphaView.byteCount == firstPayload.size() &&
                                 std::memcmp(alphaView.dataPointer, firstPayload.data(), firstPayload.size()) == 0;
            const bool betaOk = betaBytes.size() == secondPayload.size() &&
                                std::memcmp(betaBytes.data(), secondPayload.data(), secondPayload.size()) == 0;
            if (!alphaOk || !betaOk || !concurrentBundle.findResource("missing.bin").isEmpty()) {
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
    const render::EmbeddedResourceBundleMetrics renderMetrics = render::embeddedRenderResourceBundleMetrics();
    const render::EmbeddedResourceBundleMetrics applicationMetrics = application::applicationResourceBundleMetrics();
    const double totalDecompressionMilliseconds =
        renderMetrics.decompressionMilliseconds + applicationMetrics.decompressionMilliseconds;

    std::printf("[embedded-resources] RenderResources: entries=%zu compressed=%zu uncompressed=%zu decomp=%.3f ms | "
                "ApplicationResources: entries=%zu compressed=%zu uncompressed=%zu decomp=%.3f ms | total=%.3f ms\n",
                renderMetrics.entryCount, renderMetrics.compressedByteCount, renderMetrics.uncompressedByteCount,
                renderMetrics.decompressionMilliseconds, applicationMetrics.entryCount,
                applicationMetrics.compressedByteCount, applicationMetrics.uncompressedByteCount,
                applicationMetrics.decompressionMilliseconds, totalDecompressionMilliseconds);

    if (!renderMetrics.decompressionSucceeded || !applicationMetrics.decompressionSucceeded) {
        std::fprintf(stderr, "[embedded-resources] Bundle decompression failed.\n");
        return false;
    }
    if (totalDecompressionMilliseconds >= maximumAllowedDecompressionMilliseconds) {
        std::fprintf(stderr, "[embedded-resources] Decompression latency %.3f ms exceeded limit %.1f ms.\n",
                     totalDecompressionMilliseconds, maximumAllowedDecompressionMilliseconds);
        return false;
    }

    const render::EmbeddedResourceView overlayVertexShader =
        render::findEmbeddedRenderResource("shader/ui/InterfaceOverlay.vert");
    const render::EmbeddedResourceView interFont = render::findEmbeddedRenderResource("fonts/Inter.ttf");
    const render::EmbeddedResourceView moonTexture = render::findEmbeddedRenderResource("image/space/moon.webp");
    const render::EmbeddedResourceView coronaVolume =
        render::findEmbeddedRenderResource("volume/corona/psi-2020-electron-density.r16f");
    const ApplicationResourceView desktopMarkup = findApplicationResource("ui/desktop.rml");
    const ApplicationResourceView desktopStylesheet = findApplicationResource("ui/desktop.rcss");

    if (overlayVertexShader.isEmpty() || !isSixteenByteAligned(overlayVertexShader.dataPointer) ||
        interFont.isEmpty() || !isSixteenByteAligned(interFont.dataPointer) || moonTexture.isEmpty() ||
        !isSixteenByteAligned(moonTexture.dataPointer) || coronaVolume.isEmpty() ||
        !isSixteenByteAligned(coronaVolume.dataPointer) || coronaVolume.byteCount != expectedCoronaVolumeByteCount ||
        desktopMarkup.isEmpty() || !isSixteenByteAligned(desktopMarkup.dataPointer) || desktopStylesheet.isEmpty() ||
        !isSixteenByteAligned(desktopStylesheet.dataPointer)) {
        std::fprintf(stderr, "[embedded-resources] Expected embedded resource missing, wrong size, or unaligned.\n");
        return false;
    }

#if defined(__APPLE__)
    const bool shaderHeaderValid =
        overlayVertexShader.byteCount >= 4U && std::memcmp(overlayVertexShader.dataPointer, "MTLB", 4U) == 0;
#else
    const bool shaderHeaderValid =
        overlayVertexShader.byteCount >= 4U && std::memcmp(overlayVertexShader.dataPointer, "DXBC", 4U) == 0;
#endif
    const bool webpHeaderValid = moonTexture.byteCount >= 12U &&
                                 std::memcmp(moonTexture.dataPointer, "RIFF", 4U) == 0 &&
                                 std::memcmp(moonTexture.dataPointer + 8U, "WEBP", 4U) == 0;
    const bool coronaPrefixValid = coronaVolume.dataPointer[0] == 0x52U && coronaVolume.dataPointer[1] == 0x47U;
    const bool missingRejected = render::findEmbeddedRenderResource("shader/does-not-exist.vert").isEmpty() &&
                                 findApplicationResource("ui/does-not-exist.rml").isEmpty();

    if (!shaderHeaderValid || !webpHeaderValid || !coronaPrefixValid || !missingRejected) {
        std::fprintf(stderr, "[embedded-resources] Payload header or missing-entry contract check failed.\n");
        return false;
    }

    return verifySixteenBitFilterRoundTrip() && verifyCorruptedBundleRejection() && verifyConcurrentBundleLookup();
}

} // namespace derivean::application::test
