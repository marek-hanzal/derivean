// Cohesive @engine hot/cold cache-line throughput benchmarks (289 lines): measures interleaved array-of-structures
// vs split hot/cold scans over JoltBodyPool, RegionalActiveTileStore, and StratifiedArchivedTiles with exact parity.
#include "jolt/schema/JoltBodyPoolColdMetadata.hpp"
#include "jolt/schema/JoltBodyPoolHotEntry.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/service/InternalMesoscaleTileCacheStore.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotMap.hpp"
#include "slot-map/schema/LeastRecentlyUsedSplitSlotMap.hpp"
#include "slot-map/schema/SplitHotColdSlotMap.hpp"
#include "stratified-continuum/schema/ArchivedStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::slotMap;

struct InterleavedJoltBodyBeforeRecord {
    jolt::JoltBodyPoolHotEntry hot{};
    jolt::JoltBodyPoolColdMetadata cold{};
};

struct InterleavedRegionalTileBeforeRecord {
    regionalLandscape::RegionalLandscapeTileKey tileKey{};
    regionalLandscape::RegionalLandscapeTileData tileData{};
    std::uint32_t activePinCount = 0U;
};

inline void preventBenchmarkElimination(std::uint64_t& value) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    asm volatile("" : "+r,m"(value) : : "memory");
#else
    volatile std::uint64_t sink = value;
    value = sink;
#endif
}

template <typename ScanCallable>
[[nodiscard]] double measureMedianBatchScanMilliseconds(std::uint32_t passesPerSample, std::uint64_t& checksumOut,
                                                        ScanCallable&& scanOnce) {
    checksumOut = scanOnce();
    preventBenchmarkElimination(checksumOut);
    constexpr std::size_t sampleCount = 7U;
    std::array<double, sampleCount> samplesMilliseconds{};
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const auto startClock = std::chrono::steady_clock::now();
        for (std::uint32_t passIndex = 0U; passIndex < passesPerSample; ++passIndex) {
            std::uint64_t passChecksum = scanOnce();
            preventBenchmarkElimination(passChecksum);
        }
        const auto endClock = std::chrono::steady_clock::now();
        samplesMilliseconds[sampleIndex] = std::chrono::duration<double, std::milli>(endClock - startClock).count();
    }
    std::sort(samplesMilliseconds.begin(), samplesMilliseconds.end());
    return samplesMilliseconds[sampleCount / 2U];
}

void printEngineHotColdReport(const char* label, std::size_t slotCount, std::size_t originalBytes, std::size_t hotBytes,
                              std::size_t coldBytes, double interleavedMilliseconds, double splitMilliseconds) {
    const double reductionPercent = (1.0 - static_cast<double>(hotBytes) / static_cast<double>(originalBytes)) * 100.0;
    const double speedupRatio = splitMilliseconds > 0.0 ? (interleavedMilliseconds / splitMilliseconds) : 0.0;
    std::printf("  [hot-cold-bench] %-26s slots=%-6zu before=%-5zuB hot=%-3zuB cold=%-5zuB cacheLineReduction=%5.1f%% "
                "interleaved=%.3fms split=%.3fms speedup=%.2fx\n",
                label, slotCount, originalBytes, hotBytes, coldBytes, reductionPercent, interleavedMilliseconds,
                splitMilliseconds, speedupRatio);
}

[[nodiscard]] bool benchmarkJoltBodyPoolHotScan() {
    constexpr std::size_t slotCount = 65'536U;
    constexpr std::uint32_t passesPerSample = 16U;
    std::vector<InterleavedJoltBodyBeforeRecord> interleavedBodies(slotCount);

    struct BenchmarkBodyTag {};

    SplitHotColdSlotMap<jolt::JoltBodyPoolHotEntry, jolt::JoltBodyPoolColdMetadata, BenchmarkBodyTag> splitBodies;
    splitBodies.reserve(slotCount);

    for (std::size_t index = 0U; index < slotCount; ++index) {
        const jolt::JoltBodyPoolHotEntry hotEntry{
            .bodyIdentifier = JPH::BodyID(static_cast<JPH::uint32>(index + 1U)),
            .objectLayer = static_cast<JPH::ObjectLayer>(index & 3U),
            .motionType = static_cast<std::uint8_t>(index % 3U),
            .active = (index & 7U) != 0U,
        };
        const jolt::JoltBodyPoolColdMetadata coldMetadata{
            .creationSequence = static_cast<std::uint64_t>(index) + 1U,
            .isSensor = (index & 15U) == 0U,
        };
        interleavedBodies[index] = InterleavedJoltBodyBeforeRecord{.hot = hotEntry, .cold = coldMetadata};
        static_cast<void>(splitBodies.emplace(hotEntry, coldMetadata));
    }

    std::uint64_t interleavedChecksum = 0U;
    const double interleavedMilliseconds =
        measureMedianBatchScanMilliseconds(passesPerSample, interleavedChecksum, [&]() noexcept {
            std::uint64_t accumulator = 0U;
            for (const InterleavedJoltBodyBeforeRecord& record : interleavedBodies) {
                if (record.hot.active) {
                    accumulator += static_cast<std::uint64_t>(record.hot.bodyIdentifier.GetIndexAndSequenceNumber()) ^
                                   static_cast<std::uint64_t>(record.hot.objectLayer + record.hot.motionType);
                }
            }
            return accumulator;
        });

    std::uint64_t splitChecksum = 0U;
    const double splitMilliseconds = measureMedianBatchScanMilliseconds(passesPerSample, splitChecksum, [&]() noexcept {
        std::uint64_t accumulator = 0U;
        for (const jolt::JoltBodyPoolHotEntry& hotEntry : splitBodies.hotSpan()) {
            if (hotEntry.active) {
                accumulator += static_cast<std::uint64_t>(hotEntry.bodyIdentifier.GetIndexAndSequenceNumber()) ^
                               static_cast<std::uint64_t>(hotEntry.objectLayer + hotEntry.motionType);
            }
        }
        return accumulator;
    });

    printEngineHotColdReport("JoltBodyPool", slotCount, sizeof(InterleavedJoltBodyBeforeRecord),
                             sizeof(jolt::JoltBodyPoolHotEntry), sizeof(jolt::JoltBodyPoolColdMetadata),
                             interleavedMilliseconds, splitMilliseconds);
    return interleavedChecksum == splitChecksum && interleavedChecksum != 0U;
}

[[nodiscard]] bool benchmarkRegionalLandscapeTileEvictionScan() {
    using RegionalStore =
        regionalLandscape::detail::SingleFlightLruTileStore<regionalLandscape::RegionalLandscapeTileData>;
    constexpr std::size_t slotCount = 65'536U;
    constexpr std::uint32_t passesPerSample = 8U;

    struct BenchmarkInterleavedTileTag {};

    struct BenchmarkSplitTileTag {};

    LeastRecentlyUsedSlotMap<InterleavedRegionalTileBeforeRecord, BenchmarkInterleavedTileTag> interleavedTiles;
    LeastRecentlyUsedSplitSlotMap<RegionalStore::ActiveTileHotEntry, RegionalStore::ActiveTileColdEntry,
                                  BenchmarkSplitTileTag>
        splitTiles;
    interleavedTiles.reserve(slotCount);
    splitTiles.reserve(slotCount);
    std::vector<SlotHandle<BenchmarkInterleavedTileTag>> interleavedHandles;
    std::vector<SlotHandle<BenchmarkSplitTileTag>> splitHandles;
    interleavedHandles.reserve(slotCount);
    splitHandles.reserve(slotCount);

    for (std::size_t index = 0U; index < slotCount; ++index) {
        const regionalLandscape::RegionalLandscapeTileKey tileKey{
            .cubeFaceIndex = static_cast<std::uint32_t>(index % 6U),
            .tileColumn = static_cast<std::uint32_t>(index & 1023U),
            .tileRow = static_cast<std::uint32_t>(index >> 10U),
        };
        const std::uint32_t pinCount = (index & 31U) == 0U ? 1U : 0U;
        interleavedHandles.push_back(interleavedTiles.emplaceMostRecentlyUsed(InterleavedRegionalTileBeforeRecord{
            .tileKey = tileKey,
            .tileData = regionalLandscape::RegionalLandscapeTileData{.uniformZero = false, .gridSide = 224U},
            .activePinCount = pinCount,
        }));
        splitHandles.push_back(splitTiles.emplaceMostRecentlyUsed(
            RegionalStore::ActiveTileHotEntry{.tileKey = tileKey, .activePinCount = pinCount},
            RegionalStore::ActiveTileColdEntry{
                .tileData = regionalLandscape::RegionalLandscapeTileData{.uniformZero = false, .gridSide = 224U},
                .lastSolveMilliseconds = 1.25,
                .publishSequence = static_cast<std::uint64_t>(index) + 1U,
            }));
    }

    // Apply identical pseudo-random recency touches to mirror realistic eviction-walk access patterns.
    std::uint64_t state = 0x517C'C1B7'2722'0A95ULL;
    for (std::size_t touchStep = 0U; touchStep < slotCount / 2U; ++touchStep) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        const std::size_t targetIndex = static_cast<std::size_t>((state >> 16U) % slotCount);
        static_cast<void>(interleavedTiles.touchMostRecentlyUsed(interleavedHandles[targetIndex]));
        static_cast<void>(splitTiles.touchMostRecentlyUsed(splitHandles[targetIndex]));
    }

    std::uint64_t interleavedChecksum = 0U;
    const double interleavedMilliseconds =
        measureMedianBatchScanMilliseconds(passesPerSample, interleavedChecksum, [&]() noexcept {
            std::uint64_t unpinnedHash = 0U;
            interleavedTiles.forEachFromLeastRecentlyUsed(
                [&](SlotHandle<BenchmarkInterleavedTileTag>,
                    const InterleavedRegionalTileBeforeRecord& record) noexcept {
                    if (record.activePinCount == 0U) {
                        unpinnedHash += static_cast<std::uint64_t>(record.tileKey.cubeFaceIndex) +
                                        (static_cast<std::uint64_t>(record.tileKey.tileColumn) << 3U) +
                                        static_cast<std::uint64_t>(record.tileKey.tileRow);
                    }
                });
            return unpinnedHash;
        });

    std::uint64_t splitChecksum = 0U;
    const double splitMilliseconds = measureMedianBatchScanMilliseconds(passesPerSample, splitChecksum, [&]() noexcept {
        std::uint64_t unpinnedHash = 0U;
        splitTiles.forEachHotFromLeastRecentlyUsed(
            [&](SlotHandle<BenchmarkSplitTileTag>, const RegionalStore::ActiveTileHotEntry& hotEntry) noexcept {
                if (hotEntry.activePinCount == 0U) {
                    unpinnedHash += static_cast<std::uint64_t>(hotEntry.tileKey.cubeFaceIndex) +
                                    (static_cast<std::uint64_t>(hotEntry.tileKey.tileColumn) << 3U) +
                                    static_cast<std::uint64_t>(hotEntry.tileKey.tileRow);
                }
            });
        return unpinnedHash;
    });

    printEngineHotColdReport("RegionalActiveTileStore", slotCount, sizeof(InterleavedRegionalTileBeforeRecord),
                             sizeof(RegionalStore::ActiveTileHotEntry), sizeof(RegionalStore::ActiveTileColdEntry),
                             interleavedMilliseconds, splitMilliseconds);
    return interleavedChecksum == splitChecksum && interleavedChecksum != 0U;
}

[[nodiscard]] bool benchmarkStratifiedArchivedTileFilterScan() {
    using ArchivedHot = stratifiedContinuum::StratifiedMatterVolumeTileCache::ArchivedTileSlotHot;
    constexpr std::size_t slotCount = 8'192U;
    constexpr std::uint32_t passesPerSample = 16U;
    std::vector<stratifiedContinuum::ArchivedStratifiedMatterVolumeTile> interleavedArchived(slotCount);

    struct BenchmarkArchivedTag {};

    LeastRecentlyUsedSplitSlotMap<ArchivedHot, stratifiedContinuum::ArchivedStratifiedMatterVolumeTile,
                                  BenchmarkArchivedTag>
        splitArchived;
    splitArchived.reserve(slotCount);

    for (std::size_t index = 0U; index < slotCount; ++index) {
        const stratifiedContinuum::StratifiedMatterVolumeTileKey tileKey{
            .cubeFaceIndex = (index & 63U) == 0U ? stratifiedContinuum::explicitStratifiedTileCubeFaceIndex
                                                 : static_cast<std::uint32_t>(index % 6U),
            .tileIndexEast = static_cast<std::uint32_t>(index & 255U),
            .tileIndexNorth = static_cast<std::uint32_t>(index >> 8U),
        };
        const bool isActive = ((index >> 6U) & 3U) != 0U;
        stratifiedContinuum::ArchivedStratifiedMatterVolumeTile record{};
        record.key = tileKey;
        record.active = isActive;
        interleavedArchived[index] = record;
        static_cast<void>(
            splitArchived.emplaceMostRecentlyUsed(ArchivedHot{.key = tileKey, .active = isActive}, std::move(record)));
    }

    std::uint64_t interleavedChecksum = 0U;
    const double interleavedMilliseconds =
        measureMedianBatchScanMilliseconds(passesPerSample, interleavedChecksum, [&]() noexcept {
            std::uint64_t explicitMatches = 0U;
            for (const auto& record : interleavedArchived) {
                if (record.active &&
                    record.key.cubeFaceIndex == stratifiedContinuum::explicitStratifiedTileCubeFaceIndex) {
                    explicitMatches +=
                        static_cast<std::uint64_t>(record.key.tileIndexEast + record.key.tileIndexNorth + 1U);
                }
            }
            return explicitMatches;
        });

    std::uint64_t splitChecksum = 0U;
    const double splitMilliseconds = measureMedianBatchScanMilliseconds(passesPerSample, splitChecksum, [&]() noexcept {
        std::uint64_t explicitMatches = 0U;
        for (const ArchivedHot& hotSlot : splitArchived.hotSpan()) {
            if (hotSlot.active &&
                hotSlot.key.cubeFaceIndex == stratifiedContinuum::explicitStratifiedTileCubeFaceIndex) {
                explicitMatches +=
                    static_cast<std::uint64_t>(hotSlot.key.tileIndexEast + hotSlot.key.tileIndexNorth + 1U);
            }
        }
        return explicitMatches;
    });

    printEngineHotColdReport("StratifiedArchivedTiles", slotCount,
                             sizeof(stratifiedContinuum::ArchivedStratifiedMatterVolumeTile), sizeof(ArchivedHot),
                             sizeof(stratifiedContinuum::ArchivedStratifiedMatterVolumeTile), interleavedMilliseconds,
                             splitMilliseconds);
    return interleavedChecksum == splitChecksum && interleavedChecksum != 0U;
}

} // namespace

[[nodiscard]] bool runHotColdCacheBenchmarks() {
    return benchmarkJoltBodyPoolHotScan() && benchmarkRegionalLandscapeTileEvictionScan() &&
           benchmarkStratifiedArchivedTileFilterScan();
}

} // namespace derivean::engine::test
