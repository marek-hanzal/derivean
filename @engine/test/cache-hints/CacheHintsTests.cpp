// Unit correctness, alignment/overlap edge cases, and hot L1/L2 cache-preservation benchmark for
// @engine/src/cache-hints.
#include "cache-hints/CacheHintsTests.hpp"

#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "cache-hints/fn/SoftwarePrefetch.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <new>
#include <numeric>
#include <vector>

namespace derivean::engine::test {
namespace {

struct alignas(128) CacheLineChaseNode {
    std::uint32_t nextNodeIndex = 0U;
    std::uint32_t paddingWords[31]{};
};

[[nodiscard]] __attribute__((noinline)) std::uint64_t walkHotWorkingSetCacheLines(const CacheLineChaseNode* nodes,
                                                                                  std::size_t nodeCount) noexcept {
    std::uint32_t currentIndex = 0U;
    std::uint64_t checksum = 0U;
    for (std::size_t stepIndex = 0U; stepIndex < nodeCount; ++stepIndex) {
        currentIndex = nodes[currentIndex].nextNodeIndex;
        checksum += currentIndex;
    }
    return checksum;
}

__attribute__((noinline)) void copyRegularCacheAllocatingBytes(void* destinationByteAddress,
                                                               const void* sourceByteAddress,
                                                               std::size_t byteCount) noexcept {
    auto* destinationBytes = static_cast<std::uint8_t*>(destinationByteAddress);
    const auto* sourceBytes = static_cast<const std::uint8_t*>(sourceByteAddress);
    constexpr std::size_t strideBytes = 64U;
    std::size_t byteOffset = 0U;
    for (; byteOffset + strideBytes <= byteCount; byteOffset += strideBytes) {
        std::memcpy(destinationBytes + byteOffset, sourceBytes + byteOffset, strideBytes);
    }
    if (byteOffset < byteCount) {
        std::memcpy(destinationBytes + byteOffset, sourceBytes + byteOffset, byteCount - byteOffset);
    }
}

[[nodiscard]] bool verifyNonTemporalCopyEdgeCases() {
    constexpr std::array<std::size_t, 12U> testSizes{0U,  1U,   7U,   15U,  63U,   64U,
                                                     65U, 127U, 128U, 129U, 4096U, 4U * 1024U * 1024U};
    constexpr std::array<std::size_t, 5U> misalignmentOffsets{0U, 1U, 7U, 16U, 63U};

    for (const std::size_t byteCount : testSizes) {
        const std::size_t offsetTrialCount = (byteCount >= 4U * 1024U * 1024U) ? 1U : misalignmentOffsets.size();
        for (std::size_t offsetSlot = 0U; offsetSlot < offsetTrialCount; ++offsetSlot) {
            const std::size_t destinationOffset = misalignmentOffsets[offsetSlot];
            const std::size_t sourceOffset = misalignmentOffsets[(offsetSlot + 2U) % misalignmentOffsets.size()];
            constexpr std::size_t guardBytes = 128U;
            const std::size_t totalAllocationBytes = byteCount + guardBytes * 2U + 64U;
            std::vector<std::uint8_t> sourceStorage(totalAllocationBytes);
            std::vector<std::uint8_t> destinationStorage(totalAllocationBytes, 0xCCU);

            for (std::size_t byteIndex = 0U; byteIndex < byteCount; ++byteIndex) {
                sourceStorage[guardBytes + sourceOffset + byteIndex] =
                    static_cast<std::uint8_t>((byteIndex * 131U + offsetSlot * 17U + 29U) & 0xFFU);
            }

            const std::size_t streamingThresholdBytes = (byteCount >= 256U * 1024U)
                                                            ? cacheHints::nonTemporalStreamingThresholdBytes
                                                            : cacheHints::nonTemporalStoreAlignmentBytes;
            cacheHints::copyNonTemporalBytes(destinationStorage.data() + guardBytes + destinationOffset,
                                             sourceStorage.data() + guardBytes + sourceOffset, byteCount,
                                             streamingThresholdBytes);

            for (std::size_t guardIndex = 0U; guardIndex < guardBytes + destinationOffset; ++guardIndex) {
                if (destinationStorage[guardIndex] != 0xCCU) {
                    std::fprintf(stderr, "FAIL cacheHints: leading sentinel corrupted (size=%zu offset=%zu)\n",
                                 byteCount, destinationOffset);
                    return false;
                }
            }
            for (std::size_t guardIndex = guardBytes + destinationOffset + byteCount; guardIndex < totalAllocationBytes;
                 ++guardIndex) {
                if (destinationStorage[guardIndex] != 0xCCU) {
                    std::fprintf(stderr, "FAIL cacheHints: trailing sentinel corrupted (size=%zu offset=%zu)\n",
                                 byteCount, destinationOffset);
                    return false;
                }
            }
            if (byteCount > 0U && std::memcmp(destinationStorage.data() + guardBytes + destinationOffset,
                                              sourceStorage.data() + guardBytes + sourceOffset, byteCount) != 0) {
                std::fprintf(stderr,
                             "FAIL cacheHints: byte mismatch (size=%zu destinationOffset=%zu sourceOffset=%zu)\n",
                             byteCount, destinationOffset, sourceOffset);
                return false;
            }
        }
    }

    alignas(64) std::array<std::uint8_t, 64U> alignedSource{};
    alignas(64) std::array<std::uint8_t, 64U> alignedDestination{};
    for (std::size_t byteIndex = 0U; byteIndex < alignedSource.size(); ++byteIndex) {
        alignedSource[byteIndex] = static_cast<std::uint8_t>(0xA0U ^ byteIndex);
    }
    cacheHints::storeNonTemporal64ByteAligned(alignedDestination.data(), alignedSource.data());
    cacheHints::flushNonTemporalStores();
    if (std::memcmp(alignedDestination.data(), alignedSource.data(), 64U) != 0) {
        std::fprintf(stderr, "FAIL cacheHints: storeNonTemporal64ByteAligned mismatch\n");
        return false;
    }
    alignedDestination.fill(0U);
    cacheHints::detail::storeNonTemporal64ByteAlignedHighway(alignedDestination.data(), alignedSource.data());
    cacheHints::flushNonTemporalStores();
    if (std::memcmp(alignedDestination.data(), alignedSource.data(), 64U) != 0) {
        std::fprintf(stderr, "FAIL cacheHints: storeNonTemporal64ByteAlignedHighway mismatch\n");
        return false;
    }

    std::vector<std::uint8_t> overlapBuffer(512U);
    std::iota(overlapBuffer.begin(), overlapBuffer.end(), std::uint8_t{1U});
    std::vector<std::uint8_t> expectedOverlap = overlapBuffer;
    std::memmove(expectedOverlap.data() + 32U, overlapBuffer.data(), 256U);
    cacheHints::copyNonTemporalBytes(overlapBuffer.data() + 32U, overlapBuffer.data(), 256U, 64U);
    if (overlapBuffer != expectedOverlap) {
        std::fprintf(stderr, "FAIL cacheHints: overlapping copy fallback mismatch\n");
        return false;
    }
    cacheHints::copyNonTemporalBytes(nullptr, overlapBuffer.data(), 64U);
    cacheHints::copyNonTemporalBytes(overlapBuffer.data(), nullptr, 64U);
    cacheHints::copyNonTemporalBytes(overlapBuffer.data(), overlapBuffer.data(), 64U);

    constexpr std::array<std::uint32_t, 4U> prefetchIndices{0U, 64U, 128U, 256U};
    cacheHints::prefetchReadHighLocality(overlapBuffer.data());
    cacheHints::prefetchReadLowLocality(overlapBuffer.data());
    cacheHints::prefetchWrite(overlapBuffer.data());
    cacheHints::prefetchWriteLowLocality(overlapBuffer.data());
    cacheHints::prefetchIndexedElementsLowLocality(prefetchIndices.data(), prefetchIndices.size(),
                                                   overlapBuffer.data());
    return true;
}

[[nodiscard]] bool verifyHotWorkingSetCachePreservationBenchmark() {
    constexpr std::size_t hotWorkingSetBytes = 8U * 1024U * 1024U;
    constexpr std::size_t hotLineCount = hotWorkingSetBytes / sizeof(CacheLineChaseNode);
    constexpr std::size_t stagingCopyBytes = 24U * 1024U * 1024U;

    auto* hotNodes = static_cast<CacheLineChaseNode*>(::operator new(hotWorkingSetBytes, std::align_val_t{128}));
    std::size_t strideStep = 97U;
    while (std::gcd(strideStep, hotLineCount) != 1U) {
        strideStep += 2U;
    }
    for (std::size_t nodeIndex = 0U; nodeIndex < hotLineCount; ++nodeIndex) {
        hotNodes[nodeIndex].nextNodeIndex = static_cast<std::uint32_t>((nodeIndex + strideStep) % hotLineCount);
    }

    auto* sourceBuffer = static_cast<std::uint8_t*>(::operator new(stagingCopyBytes, std::align_val_t{128}));
    auto* regularDestination = static_cast<std::uint8_t*>(::operator new(stagingCopyBytes, std::align_val_t{128}));
    auto* streamingDestination = static_cast<std::uint8_t*>(::operator new(stagingCopyBytes, std::align_val_t{128}));
    std::memset(sourceBuffer, 0x5A, stagingCopyBytes);
    std::memset(regularDestination, 0x00, stagingCopyBytes);
    std::memset(streamingDestination, 0x00, stagingCopyBytes);

    volatile std::uint64_t accumulatorSink = 0U;
    std::vector<double> regularCopySamples{};
    std::vector<double> streamingCopySamples{};
    std::vector<double> hotAfterRegularSamples{};
    std::vector<double> hotAfterStreamingSamples{};
    constexpr int benchmarkRounds = 9;
    for (int roundIndex = 0; roundIndex < benchmarkRounds; ++roundIndex) {
        accumulatorSink += walkHotWorkingSetCacheLines(hotNodes, hotLineCount);
        const auto regularCopyStart = std::chrono::steady_clock::now();
        copyRegularCacheAllocatingBytes(regularDestination, sourceBuffer, stagingCopyBytes);
        regularCopySamples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - regularCopyStart).count());
        const auto hotRegularStart = std::chrono::steady_clock::now();
        accumulatorSink += walkHotWorkingSetCacheLines(hotNodes, hotLineCount);
        hotAfterRegularSamples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - hotRegularStart).count());

        accumulatorSink += walkHotWorkingSetCacheLines(hotNodes, hotLineCount);
        const auto streamingCopyStart = std::chrono::steady_clock::now();
        cacheHints::copyNonTemporalBytes(streamingDestination, sourceBuffer, stagingCopyBytes);
        streamingCopySamples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - streamingCopyStart).count());
        const auto hotStreamingStart = std::chrono::steady_clock::now();
        accumulatorSink += walkHotWorkingSetCacheLines(hotNodes, hotLineCount);
        hotAfterStreamingSamples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - hotStreamingStart).count());
    }

    const bool exactMatch = std::memcmp(regularDestination, streamingDestination, stagingCopyBytes) == 0;
    const auto computeMedian = [](std::vector<double>& values) {
        std::ranges::sort(values);
        return values[values.size() / 2U];
    };
    const double regularCopyMilliseconds = computeMedian(regularCopySamples);
    const double streamingCopyMilliseconds = computeMedian(streamingCopySamples);
    const double hotRegularMilliseconds = computeMedian(hotAfterRegularSamples);
    const double hotStreamingMilliseconds = computeMedian(hotAfterStreamingSamples);
    std::printf("[cache-hints] 24 MiB staging copy | regular=%.3f ms vs nonTemporal=%.3f ms (%.2fx) | 8 MiB hot-set "
                "reload: regular=%.3f ms vs nonTemporal=%.3f ms (%.2fx cache preservation)\n",
                regularCopyMilliseconds, streamingCopyMilliseconds, regularCopyMilliseconds / streamingCopyMilliseconds,
                hotRegularMilliseconds, hotStreamingMilliseconds, hotRegularMilliseconds / hotStreamingMilliseconds);
    std::fflush(stdout);

    ::operator delete(hotNodes, std::align_val_t{128});
    ::operator delete(sourceBuffer, std::align_val_t{128});
    ::operator delete(regularDestination, std::align_val_t{128});
    ::operator delete(streamingDestination, std::align_val_t{128});
    static_cast<void>(accumulatorSink);
    return exactMatch;
}

} // namespace

bool checkCacheHints() {
    return verifyNonTemporalCopyEdgeCases() && verifyHotWorkingSetCachePreservationBenchmark();
}

} // namespace derivean::engine::test
