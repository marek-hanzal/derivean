#include "jolt/service/JoltBodyPool.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "regional-landscape/service/InternalMesoscaleTileCacheStore.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"

#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

[[nodiscard]] bool verifyJoltBodyPoolLifecycle() {
    const auto joltLibrary = jolt::acquireSharedJoltLibrary();
    surfaceExplorer::TerrainLayers layers;
    JPH::PhysicsSystem physicsSystem;
    physicsSystem.Init(64, 0, 64, 64, layers, layers, layers);

    jolt::JoltBodyPool bodyPool;
    const JPH::RefConst<JPH::Shape> boxShape = new JPH::BoxShape(JPH::Vec3(1.0f, 1.0f, 1.0f));
    const JPH::BodyCreationSettings firstSettings(boxShape, JPH::RVec3(0.0, 2.0, 0.0), JPH::Quat::sIdentity(),
                                                  JPH::EMotionType::Static, 0);
    const JPH::BodyCreationSettings secondSettings(boxShape, JPH::RVec3(4.0, 2.0, 0.0), JPH::Quat::sIdentity(),
                                                   JPH::EMotionType::Static, 0);

    const auto firstDiagnosticTag = stringIdentifier::makeCompileTimeStringIdentifier("collision-box-alpha");
    const auto secondDiagnosticTag = stringIdentifier::makeCompileTimeStringIdentifier("collision-box-beta");
    const jolt::JoltBodyHandle firstHandle =
        bodyPool.createAndAddBody(physicsSystem, firstSettings, JPH::EActivation::DontActivate, firstDiagnosticTag);
    const jolt::JoltBodyHandle secondHandle =
        bodyPool.createAndAddBody(physicsSystem, secondSettings, JPH::EActivation::DontActivate, secondDiagnosticTag);
    const jolt::JoltBodyPoolHotEntry* firstHotEntry = bodyPool.findHotEntry(firstHandle);
    const jolt::JoltBodyPoolColdMetadata* firstColdMetadata = bodyPool.findColdMetadata(firstHandle);
    if (!firstHandle.isValid() || !secondHandle.isValid() || bodyPool.activeBodyCount() != 2U ||
        bodyPool.findBodyIdentifier(firstHandle).IsInvalid() || bodyPool.entries().size() != 2U ||
        bodyPool.coldMetadataEntries().size() != 2U || firstHotEntry == nullptr || firstColdMetadata == nullptr ||
        firstColdMetadata->diagnosticTag != firstDiagnosticTag || firstColdMetadata->shape != boxShape ||
        firstColdMetadata->creationSequence != 1U) {
        bodyPool.destroyAllBodies(physicsSystem);
        std::fprintf(stderr, "[FAIL] slotMap: JoltBodyPool createAndAddBody failed\n");
        return false;
    }
    if (!bodyPool.setPositionAndRotation(physicsSystem, firstHandle, JPH::RVec3(1.0, 3.0, 0.0), JPH::Quat::sIdentity(),
                                         JPH::EActivation::DontActivate)) {
        bodyPool.destroyAllBodies(physicsSystem);
        return false;
    }
    if (!bodyPool.destroyBody(physicsSystem, firstHandle) || bodyPool.contains(firstHandle) ||
        !bodyPool.findBodyIdentifier(firstHandle).IsInvalid() || bodyPool.findColdMetadata(firstHandle) != nullptr ||
        bodyPool.activeBodyCount() != 1U || bodyPool.findColdMetadata(secondHandle) == nullptr ||
        bodyPool.findColdMetadata(secondHandle)->diagnosticTag != secondDiagnosticTag) {
        bodyPool.destroyAllBodies(physicsSystem);
        std::fprintf(stderr, "[FAIL] slotMap: JoltBodyPool destroyBody failed\n");
        return false;
    }
    const jolt::JoltBodyHandle replacementHandle =
        bodyPool.createAndAddBody(physicsSystem, firstSettings, JPH::EActivation::DontActivate);
    if (!replacementHandle.isValid() || replacementHandle.slotIndex != firstHandle.slotIndex ||
        replacementHandle.generation == firstHandle.generation || bodyPool.contains(firstHandle) ||
        bodyPool.setPositionAndRotation(physicsSystem, firstHandle, JPH::RVec3(0.0, 0.0, 0.0), JPH::Quat::sIdentity(),
                                        JPH::EActivation::DontActivate)) {
        bodyPool.destroyAllBodies(physicsSystem);
        std::fprintf(stderr, "[FAIL] slotMap: JoltBodyPool stale handle rejection failed\n");
        return false;
    }
    bodyPool.destroyAllBodies(physicsSystem);
    return bodyPool.activeBodyCount() == 0U && !bodyPool.contains(secondHandle) &&
           !bodyPool.contains(replacementHandle);
}

[[nodiscard]] bool verifyStratifiedTileCacheHandleStabilityAndEviction() {
    using namespace derivean::engine::stratifiedContinuum;
    StratifiedMatterVolumeTileCache cache(2U, 128.0, 4U);
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const auto makeExplicitTile = [&](std::uint32_t eastIndex, bool mutated) {
        StratifiedMatterVolume volume{};
        volume.columnCountEast = 1U;
        volume.columnCountNorth = 1U;
        volume.columnSpacingMeters = 1.0;
        volume.columnSpanOffsets = {0U, 1U};
        volume.spans.push_back(StratifiedColumnSpan{.bottomElevationMeters = 0.0, .topElevationMeters = 10.0});
        auto tile = buildExplicitStratifiedMatterVolumeTile(
            StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, eastIndex, 0U},
            glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, glm::dvec3{0.0, 0.0, 1.0}, 6'371'000.0, 2.0, catalog,
            std::move(volume));
        tile->hasLiveMutation = mutated;
        return tile;
    };

    const StratifiedMatterVolumeTileKey keyOne{explicitStratifiedTileCubeFaceIndex, 1U, 0U};
    const StratifiedMatterVolumeTileKey keyTwo{explicitStratifiedTileCubeFaceIndex, 2U, 0U};
    const StratifiedMatterVolumeTileKey keyThree{explicitStratifiedTileCubeFaceIndex, 3U, 0U};
    cache.registerMutableTile(makeExplicitTile(1U, false));
    cache.registerMutableTile(makeExplicitTile(2U, true));
    const auto handleOne = cache.findResidentTileHandleByKey(keyOne);
    const auto handleTwo = cache.findResidentTileHandleByKey(keyTwo);
    if (!handleOne.isValid() || !handleTwo.isValid() || !cache.findResidentTileByHandle(handleOne) ||
        !cache.findResidentTileByHandle(handleTwo)) {
        std::fprintf(stderr, "[FAIL] slotMap: StratifiedMatterVolumeTileCache handle lookup failed\n");
        return false;
    }

    // Adding a third tile must evict clean keyOne while retaining mutated keyTwo, invalidating handleOne.
    cache.registerMutableTile(makeExplicitTile(3U, false));
    const auto handleThree = cache.findResidentTileHandleByKey(keyThree);
    if (cache.findResidentTileByHandle(handleOne) != nullptr || !cache.findResidentTileByHandle(handleTwo) ||
        !handleThree.isValid() || !cache.findResidentTileByHandle(handleThree)) {
        std::fprintf(stderr, "[FAIL] slotMap: StratifiedMatterVolumeTileCache eviction/handle invalidation failed\n");
        return false;
    }
    cache.clear();
    return cache.findResidentTileByHandle(handleTwo) == nullptr &&
           cache.findResidentTileByHandle(handleThree) == nullptr;
}

[[nodiscard]] bool verifySingleFlightTileStorePinnedBatchAndExceptionPropagation() {
    using namespace derivean::engine::regionalLandscape;

    struct SyntheticTileData {
        bool uniformZero = false;
        std::uint64_t signature = 0U;
    };

    // Tiny capacity (maximumActiveTiles = 1) with a 4-tile blend batch verifies pin-safe non-livelocking eviction.
    detail::SingleFlightLruTileStore<SyntheticTileData> tinyStore(1U, SyntheticTileData{.uniformZero = true});
    RegionalTileBlendSet fourTileBlend{};
    fourTileBlend.count = 4U;
    for (std::uint32_t entryIndex = 0U; entryIndex < 4U; ++entryIndex) {
        fourTileBlend.entries[entryIndex].tileKey = RegionalLandscapeTileKey{0U, entryIndex, 7U};
    }

    std::atomic<std::uint32_t> failureCount{0U};
    constexpr std::uint32_t workerCount = 8U;
    std::vector<std::jthread> workers;
    workers.reserve(workerCount);
    for (std::uint32_t workerIndex = 0U; workerIndex < workerCount; ++workerIndex) {
        workers.emplace_back([&, workerIndex]() {
            for (std::uint32_t iteration = 0U; iteration < 32U; ++iteration) {
                const std::uint64_t sum = tinyStore.sampleBatch(
                    fourTileBlend,
                    [](const RegionalLandscapeTileKey& tileKey) {
                        return SyntheticTileData{
                            .uniformZero = false,
                            .signature = 1000U + static_cast<std::uint64_t>(tileKey.tileColumn) * 17U +
                                         static_cast<std::uint64_t>(tileKey.tileRow),
                        };
                    },
                    [](const std::array<const SyntheticTileData*, maximumRegionalBlendTiles>& tiles) noexcept {
                        std::uint64_t total = 0U;
                        for (std::uint32_t slot = 0U; slot < 4U; ++slot) {
                            total += tiles[slot] != nullptr ? tiles[slot]->signature : 0U;
                        }
                        return total;
                    });
                const std::uint64_t expectedSum =
                    (1000U + 7U) + (1000U + 17U + 7U) + (1000U + 34U + 7U) + (1000U + 51U + 7U);
                if (sum != expectedSum) {
                    failureCount.fetch_add(1U, std::memory_order_relaxed);
                }
                static_cast<void>(workerIndex);
            }
        });
    }
    workers.clear();
    const RegionalLandscapeCacheStatistics afterStatistics = tinyStore.statistics();
    if (failureCount.load() != 0U || afterStatistics.residentActiveTileCount > 1U ||
        afterStatistics.activeTilesSolved == 0U) {
        std::fprintf(stderr,
                     "[FAIL] slotMap: SingleFlightLruTileStore tiny-capacity batch check failed (failures=%u "
                     "resident=%zu)\n",
                     failureCount.load(), afterStatistics.residentActiveTileCount);
        return false;
    }

    // Duplicate tileKey entries inside one blendSet must balance activePinCount and still trim down to capacity.
    RegionalTileBlendSet duplicateKeyBlend{};
    duplicateKeyBlend.count = 3U;
    duplicateKeyBlend.entries[0U].tileKey = RegionalLandscapeTileKey{1U, 2U, 3U};
    duplicateKeyBlend.entries[1U].tileKey = RegionalLandscapeTileKey{1U, 2U, 3U};
    duplicateKeyBlend.entries[2U].tileKey = RegionalLandscapeTileKey{1U, 4U, 5U};
    const std::uint64_t duplicateSum = tinyStore.sampleBatch(
        duplicateKeyBlend,
        [](const RegionalLandscapeTileKey& tileKey) {
            return SyntheticTileData{.uniformZero = false, .signature = 50U + tileKey.tileColumn};
        },
        [](const std::array<const SyntheticTileData*, maximumRegionalBlendTiles>& tiles) noexcept {
            return tiles[0U]->signature + tiles[1U]->signature + tiles[2U]->signature;
        });
    if (duplicateSum != (52U + 52U + 54U) || tinyStore.statistics().residentActiveTileCount > 1U) {
        std::fprintf(stderr, "[FAIL] slotMap: duplicate-key batch pin balance check failed\n");
        return false;
    }

    // Verify exception propagation wakes all concurrent single-flight waiters without deadlocking.
    detail::SingleFlightLruTileStore<SyntheticTileData> failingStore(4U, SyntheticTileData{.uniformZero = true});
    RegionalTileBlendSet singleBlend{};
    singleBlend.count = 1U;
    singleBlend.entries[0U].tileKey = RegionalLandscapeTileKey{2U, 3U, 4U};
    std::atomic<std::uint32_t> caughtExceptions{0U};
    std::vector<std::jthread> failingWorkers;
    failingWorkers.reserve(4U);
    for (std::uint32_t workerIndex = 0U; workerIndex < 4U; ++workerIndex) {
        failingWorkers.emplace_back([&]() {
            try {
                static_cast<void>(failingStore.sampleBatch(
                    singleBlend,
                    [](const RegionalLandscapeTileKey&) -> SyntheticTileData {
                        std::this_thread::sleep_for(std::chrono::milliseconds(2));
                        throw std::runtime_error("Injected single-flight solve failure");
                    },
                    [](const std::array<const SyntheticTileData*, maximumRegionalBlendTiles>&) noexcept {
                        return 0U;
                    }));
            } catch (const std::runtime_error&) {
                caughtExceptions.fetch_add(1U, std::memory_order_relaxed);
            }
        });
    }
    failingWorkers.clear();
    return caughtExceptions.load() == 4U;
}

} // namespace

[[nodiscard]] bool checkSlotMapEngineIntegrations() {
    return verifyJoltBodyPoolLifecycle() && verifyStratifiedTileCacheHandleStabilityAndEviction() &&
           verifySingleFlightTileStorePinnedBatchAndExceptionPropagation();
}

} // namespace derivean::engine::test
