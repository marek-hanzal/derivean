#include "resource/fn/DecompressEmbeddedResourceBundle.hpp"

#include "resource/fn/DecodeSixteenBitDeltaFilter.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <thread>
#include <vector>
#include <zstd.h>

namespace derivean::terrain {
namespace {

constexpr std::size_t embeddedResourceAlignmentBytes = 16U;

struct CompressedFrameSlice {
    std::size_t compressedOffsetBytes = 0U;
    std::size_t compressedSizeBytes = 0U;
    std::size_t uncompressedOffsetBytes = 0U;
    std::size_t uncompressedSizeBytes = 0U;
};

void reportBundleError(std::string_view bundleName, const char* errorMessage) noexcept {
    std::fprintf(stderr, "[terrain] Embedded resource bundle '%.*s': %s\n", static_cast<int>(bundleName.size()),
                 bundleName.data(), errorMessage);
}

[[nodiscard]] bool validateManifestBounds(const EmbeddedResourceBundleDescriptor& descriptor) noexcept {
    for (const EmbeddedResourceManifestEntry& entry : descriptor.manifestEntries) {
        if (entry.uncompressedOffsetBytes > descriptor.totalUncompressedSizeBytes ||
            entry.uncompressedSizeBytes > descriptor.totalUncompressedSizeBytes - entry.uncompressedOffsetBytes) {
            reportBundleError(descriptor.bundleName, "manifest entry exceeds decompressed bundle bounds");
            return false;
        }
        if (entry.filterKind == EmbeddedResourceFilterKind::SecondOrderSixteenBitDeltaByteSplit &&
            (entry.uncompressedSizeBytes % 2U) != 0U) {
            reportBundleError(descriptor.bundleName, "sixteen-bit filtered manifest entry has odd byte size");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool indexCompressedFrames(const EmbeddedResourceBundleDescriptor& descriptor,
                                         std::vector<CompressedFrameSlice>& frameSlicesOut) noexcept {
    frameSlicesOut.clear();
    std::size_t compressedCursorBytes = 0U;
    std::size_t uncompressedCursorBytes = 0U;

    try {
        while (compressedCursorBytes < descriptor.compressedBytes.size()) {
            const std::uint8_t* const framePointer = descriptor.compressedBytes.data() + compressedCursorBytes;
            const std::size_t remainingCompressedBytes = descriptor.compressedBytes.size() - compressedCursorBytes;
            const std::size_t frameCompressedBytes =
                ZSTD_findFrameCompressedSize(framePointer, remainingCompressedBytes);
            if (ZSTD_isError(frameCompressedBytes) != 0U || frameCompressedBytes == 0U ||
                frameCompressedBytes > remainingCompressedBytes) {
                reportBundleError(descriptor.bundleName, "invalid Zstandard frame boundary");
                return false;
            }

            const unsigned long long frameContentSize = ZSTD_getFrameContentSize(framePointer, frameCompressedBytes);
            if (frameContentSize == ZSTD_CONTENTSIZE_ERROR) {
                reportBundleError(descriptor.bundleName, "invalid Zstandard frame header");
                return false;
            }
            if (frameContentSize == ZSTD_CONTENTSIZE_UNKNOWN) {
                if (compressedCursorBytes != 0U || frameCompressedBytes != descriptor.compressedBytes.size()) {
                    reportBundleError(descriptor.bundleName, "concatenated Zstandard frame is missing content size");
                    return false;
                }
                frameSlicesOut.push_back(CompressedFrameSlice{
                    .compressedOffsetBytes = 0U,
                    .compressedSizeBytes = frameCompressedBytes,
                    .uncompressedOffsetBytes = 0U,
                    .uncompressedSizeBytes = descriptor.totalUncompressedSizeBytes,
                });
                return true;
            }
            if (frameContentSize >
                static_cast<unsigned long long>(descriptor.totalUncompressedSizeBytes - uncompressedCursorBytes)) {
                reportBundleError(descriptor.bundleName, "Zstandard frame content size exceeds manifest total");
                return false;
            }

            const auto frameUncompressedBytes = static_cast<std::size_t>(frameContentSize);
            frameSlicesOut.push_back(CompressedFrameSlice{
                .compressedOffsetBytes = compressedCursorBytes,
                .compressedSizeBytes = frameCompressedBytes,
                .uncompressedOffsetBytes = uncompressedCursorBytes,
                .uncompressedSizeBytes = frameUncompressedBytes,
            });
            compressedCursorBytes += frameCompressedBytes;
            uncompressedCursorBytes += frameUncompressedBytes;
        }
    } catch (...) {
        frameSlicesOut.clear();
        return false;
    }

    if (frameSlicesOut.empty() || uncompressedCursorBytes != descriptor.totalUncompressedSizeBytes) {
        reportBundleError(descriptor.bundleName, "Zstandard frame content size does not match manifest");
        return false;
    }
    return true;
}

[[nodiscard]] bool decompressFrameSlices(const EmbeddedResourceBundleDescriptor& descriptor,
                                         std::span<const CompressedFrameSlice> frameSlices,
                                         std::uint8_t* alignedBasePointer) noexcept {
    const auto decompressOneFrame = [&](const CompressedFrameSlice& slice) noexcept -> bool {
        const std::size_t decodedBytes =
            ZSTD_decompress(alignedBasePointer + slice.uncompressedOffsetBytes, slice.uncompressedSizeBytes,
                            descriptor.compressedBytes.data() + slice.compressedOffsetBytes, slice.compressedSizeBytes);
        return ZSTD_isError(decodedBytes) == 0U && decodedBytes == slice.uncompressedSizeBytes;
    };

    if (frameSlices.size() == 1U) {
        return decompressOneFrame(frameSlices.front());
    }

    const unsigned int detectedHardwareThreads = std::thread::hardware_concurrency();
    const std::size_t maximumWorkerCount =
        (detectedHardwareThreads > 1U) ? static_cast<std::size_t>(detectedHardwareThreads) : 1U;
    const std::size_t totalThreadCount = std::min(frameSlices.size(), maximumWorkerCount);
    if (totalThreadCount <= 1U) {
        for (const CompressedFrameSlice& slice : frameSlices) {
            if (!decompressOneFrame(slice)) {
                return false;
            }
        }
        return true;
    }

    std::atomic<std::size_t> nextFrameIndex{0U};
    std::atomic_bool allFramesSucceeded{true};
    const auto workerLoop = [&]() noexcept {
        while (true) {
            const std::size_t sliceIndex = nextFrameIndex.fetch_add(1U, std::memory_order_relaxed);
            if (sliceIndex >= frameSlices.size()) {
                return;
            }
            if (!decompressOneFrame(frameSlices[sliceIndex])) {
                allFramesSucceeded.store(false, std::memory_order_relaxed);
            }
        }
    };

    std::vector<std::thread> workerThreads;
    try {
        workerThreads.reserve(totalThreadCount - 1U);
        for (std::size_t threadIndex = 1U; threadIndex < totalThreadCount; ++threadIndex) {
            workerThreads.emplace_back(workerLoop);
        }
    } catch (...) {
        for (std::thread& workerThread : workerThreads) {
            if (workerThread.joinable()) {
                workerThread.join();
            }
        }
        return false;
    }

    workerLoop();
    for (std::thread& workerThread : workerThreads) {
        workerThread.join();
    }
    return allFramesSucceeded.load(std::memory_order_relaxed);
}

} // namespace

// Decompresses a Zstandard (zstd v1.6.0, Collet & Meta Platforms 2026) embedded resource bundle (single or
// concatenated RFC 8878 frames) into a 16-byte-aligned heap buffer and reverses any per-entry lossless pre-filter.
bool decompressEmbeddedResourceBundle(const EmbeddedResourceBundleDescriptor& descriptor,
                                      std::unique_ptr<std::uint8_t[]>& alignedStorageOut,
                                      std::size_t& alignedBaseOffsetOut,
                                      double& decompressionMillisecondsOut) noexcept {
    alignedStorageOut.reset();
    alignedBaseOffsetOut = 0U;
    decompressionMillisecondsOut = 0.0;

    if (!validateManifestBounds(descriptor)) {
        return false;
    }
    if (descriptor.totalUncompressedSizeBytes == 0U) {
        return descriptor.manifestEntries.empty();
    }
    if (descriptor.compressedBytes.empty()) {
        reportBundleError(descriptor.bundleName, "compressed payload is empty");
        return false;
    }

    const auto startClock = std::chrono::steady_clock::now();

    std::vector<CompressedFrameSlice> frameSlices;
    if (!indexCompressedFrames(descriptor, frameSlices)) {
        return false;
    }

    try {
        alignedStorageOut = std::make_unique_for_overwrite<std::uint8_t[]>(descriptor.totalUncompressedSizeBytes +
                                                                           (embeddedResourceAlignmentBytes - 1U));
    } catch (...) {
        alignedStorageOut.reset();
        reportBundleError(descriptor.bundleName, "failed to allocate decompressed resource buffer");
        return false;
    }

    const auto rawStorageAddress = reinterpret_cast<std::uintptr_t>(alignedStorageOut.get());
    const std::size_t alignmentPadding =
        (embeddedResourceAlignmentBytes - (rawStorageAddress % embeddedResourceAlignmentBytes)) %
        embeddedResourceAlignmentBytes;
    std::uint8_t* const alignedBasePointer = alignedStorageOut.get() + alignmentPadding;

    if (!decompressFrameSlices(descriptor, frameSlices, alignedBasePointer)) {
        alignedStorageOut.reset();
        reportBundleError(descriptor.bundleName, "Zstandard decompression failed");
        return false;
    }

    if (!applyInverseEmbeddedResourceFilters(descriptor, alignedBasePointer)) {
        alignedStorageOut.reset();
        return false;
    }

    alignedBaseOffsetOut = alignmentPadding;
    decompressionMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count();
    return true;
}

} // namespace derivean::terrain
