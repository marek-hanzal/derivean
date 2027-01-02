// Cohesive inter-domain state digest and wavefront expansion unit (263 lines): computes 4-lane hydrodynamic digests,
// detects external physical mutations in parallel, and expands coupled wavefront tile groups with zero set allocations.
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

inline void mixDigestDouble(std::uint64_t& digestInOut, double value) noexcept {
    constexpr std::uint64_t prime = 1099511628211ULL;
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value == 0.0 ? 0.0 : value);
    digestInOut ^= bits;
    digestInOut *= prime;
}

template <typename PatchPointerContainer>
[[nodiscard]] bool groupContainsTileKey(const PatchPointerContainer& group,
                                        const WorldSurfaceFlowTileKey& tileKey) noexcept {
    return std::ranges::any_of(group, [&](const LocalSurfaceFlowPatch* tile) noexcept {
        return tile->tileKey == tileKey;
    });
}

template <typename PatchPointerContainer>
void expandCoupledWavefrontTileGroup(PersistentSurfaceFlowStore& store, PatchPointerContainer& groupInOut,
                                     core::WorkQueue* workQueue) {
    detectExternalPhysicalInputsInStore(store, workQueue);
    if (groupInOut.empty()) {
        return;
    }
    const LocalSurfaceFlowPatch& anchor = *groupInOut.front();
    if (!anchor.usesCubeFaceLattice || anchor.gridSideCells < 2U) {
        return;
    }
    const double radiusMeters = anchor.planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(anchor.gridSideCells) * anchor.cellSpacingMeters;
    const std::size_t maximumGroupTiles = std::max<std::size_t>(store.maximumCachedActiveTiles, 18U);

    bool groupHasInput = false;
    for (const LocalSurfaceFlowPatch* tile : groupInOut) {
        groupHasInput = groupHasInput || tile->hasExternalPhysicalInput;
    }

    bool adjacentHasInput = false;
    if (!groupHasInput) {
        for (const LocalSurfaceFlowPatch* tile : groupInOut) {
            for (const TileBorderSide borderSide : allCardinalBorders) {
                const WorldSurfaceFlowTileKey neighborKey =
                    resolveCardinalNeighborTileKey(tile->tileKey, borderSide, radiusMeters, tileStrideMeters);
                if (groupContainsTileKey(groupInOut, neighborKey)) {
                    continue;
                }
                const auto iterator = store.tiles.find(neighborKey);
                if (iterator == store.tiles.end()) {
                    continue;
                }
                const auto& candidate = iterator->second.patch;
                if (candidate.hasExternalPhysicalInput && candidate.hasActiveMobileFlow &&
                    candidate.completedCanonicalSubsteps == anchor.completedCanonicalSubsteps &&
                    std::abs(candidate.localElapsedSeconds - anchor.localElapsedSeconds) <= 1.0e-9 &&
                    tilesSharePermeableWetSeam(*tile, candidate)) {
                    adjacentHasInput = true;
                    break;
                }
            }
            if (adjacentHasInput) {
                break;
            }
        }
    }
    if (!groupHasInput && !adjacentHasInput) {
        return;
    }

    // A canonical coupled domain has at most 9 tiles, so stack staging keeps groupInOut free to grow on any arena
    // without introducing an inner checkpoint that could rewind caller-owned storage.
    std::array<LocalSurfaceFlowPatch*, FixedSurfaceFlowTileKeyBuffer::maximumTileKeyCount> toAdd{};

    const std::size_t initialCount = groupInOut.size();
    for (std::size_t tileIndex = 0U; tileIndex < initialCount; ++tileIndex) {
        const LocalSurfaceFlowPatch& tile = *groupInOut[tileIndex];
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            if (groupContainsTileKey(groupInOut, neighborKey)) {
                continue;
            }
            const auto iterator = store.tiles.find(neighborKey);
            if (iterator == store.tiles.end()) {
                continue;
            }
            auto& neighborPatch = iterator->second.patch;
            if (!neighborPatch.hasActiveMobileFlow || !neighborPatch.usesCubeFaceLattice ||
                !neighborPatch.sharedGraph || neighborPatch.gridSideCells != anchor.gridSideCells ||
                neighborPatch.completedCanonicalSubsteps != anchor.completedCanonicalSubsteps ||
                std::abs(neighborPatch.localElapsedSeconds - anchor.localElapsedSeconds) > 1.0e-9 ||
                !tilesSharePermeableWetSeam(tile, neighborPatch)) {
                continue;
            }
            if (!tile.hasExternalPhysicalInput && !neighborPatch.hasExternalPhysicalInput) {
                continue;
            }
            const FixedSurfaceFlowTileKeyBuffer neighborDomainKeys =
                resolveCanonicalDomainTileKeysFixed(neighborKey, radiusMeters, tileStrideMeters);
            std::size_t toAddCount = 0U;
            for (const auto& memberKey : neighborDomainKeys.span()) {
                if (groupContainsTileKey(groupInOut, memberKey)) {
                    continue;
                }
                const auto memberIterator = store.tiles.find(memberKey);
                if (memberIterator == store.tiles.end()) {
                    continue;
                }
                auto& memberPatch = memberIterator->second.patch;
                if (memberPatch.hasActiveMobileFlow && memberPatch.usesCubeFaceLattice && memberPatch.sharedGraph &&
                    memberPatch.gridSideCells == anchor.gridSideCells &&
                    memberPatch.completedCanonicalSubsteps == anchor.completedCanonicalSubsteps &&
                    std::abs(memberPatch.localElapsedSeconds - anchor.localElapsedSeconds) <= 1.0e-9 &&
                    toAddCount < toAdd.size()) {
                    toAdd[toAddCount++] = &memberPatch;
                }
            }
            if (groupInOut.size() + toAddCount <= maximumGroupTiles) {
                for (std::size_t addedIndex = 0U; addedIndex < toAddCount; ++addedIndex) {
                    LocalSurfaceFlowPatch* added = toAdd[addedIndex];
                    added->hasExternalPhysicalInput = true;
                    groupInOut.push_back(added);
                }
            }
        }
    }
    std::ranges::sort(groupInOut, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
}

} // namespace

std::uint64_t computeTileHydrodynamicStateDigest(const LocalSurfaceFlowPatch& patch) noexcept {
    constexpr std::uint64_t prime = 1099511628211ULL;
    // Four independent FNV-1a lanes break the serial 64-bit multiply latency chain portably in ISO C++23.
    std::uint64_t laneBed = 14695981039346656037ULL;
    std::uint64_t laneDepth = 14695981039346656037ULL ^ 0x9e3779b97f4a7c15ULL;
    std::uint64_t laneAccreted = 14695981039346656037ULL ^ 0xbf58476d1ce4e5b9ULL;
    std::uint64_t laneTemperature = 14695981039346656037ULL ^ 0x94d049bb133111ebULL;
    for (const auto& cell : patch.state.cells) {
        mixDigestDouble(laneBed, cell.bedElevationMeters);
        mixDigestDouble(laneDepth, cell.mobileDepthMeters);
        mixDigestDouble(laneAccreted, cell.accretedBedThicknessMeters);
        mixDigestDouble(laneTemperature, cell.temperatureKelvin);
    }
    const auto& skinTemperatures = patch.cellSkinTemperaturesKelvin;
    std::size_t skinIndex = 0U;
    for (; skinIndex + 4U <= skinTemperatures.size(); skinIndex += 4U) {
        mixDigestDouble(laneBed, skinTemperatures[skinIndex]);
        mixDigestDouble(laneDepth, skinTemperatures[skinIndex + 1U]);
        mixDigestDouble(laneAccreted, skinTemperatures[skinIndex + 2U]);
        mixDigestDouble(laneTemperature, skinTemperatures[skinIndex + 3U]);
    }
    for (; skinIndex < skinTemperatures.size(); ++skinIndex) {
        mixDigestDouble(laneTemperature, skinTemperatures[skinIndex]);
    }
    const auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    std::size_t edgeIndex = 0U;
    for (; edgeIndex + 4U <= discharges.size(); edgeIndex += 4U) {
        mixDigestDouble(laneBed, discharges[edgeIndex]);
        mixDigestDouble(laneDepth, discharges[edgeIndex + 1U]);
        mixDigestDouble(laneAccreted, discharges[edgeIndex + 2U]);
        mixDigestDouble(laneTemperature, discharges[edgeIndex + 3U]);
    }
    for (; edgeIndex < discharges.size(); ++edgeIndex) {
        mixDigestDouble(laneBed, discharges[edgeIndex]);
    }
    std::uint64_t digest = laneBed;
    digest ^= laneDepth;
    digest *= prime;
    digest ^= laneAccreted;
    digest *= prime;
    digest ^= laneTemperature;
    digest *= prime;
    return digest == 0U ? 1U : digest;
}

void markCommittedTileStateDigest(LocalSurfaceFlowPatch& patch) noexcept {
    if (patch.hasActiveMobileFlow) {
        patch.lastCommittedStateDigest = computeTileHydrodynamicStateDigest(patch);
    }
}

void detectExternalPhysicalInputsInStore(PersistentSurfaceFlowStore& store, core::WorkQueue* workQueue) {
    constexpr std::size_t inlineTileBatchCapacity = 64U;
    std::array<LocalSurfaceFlowPatch*, inlineTileBatchCapacity> candidateBatch{};
    std::size_t batchCount = 0U;
    std::atomic<bool> anyExternalMutation{false};
    const auto inspectTile = [&](LocalSurfaceFlowPatch& patch) noexcept {
        const std::uint64_t currentDigest = computeTileHydrodynamicStateDigest(patch);
        if (currentDigest != patch.lastCommittedStateDigest) {
            patch.hasExternalPhysicalInput = true;
            patch.lastCommittedStateDigest = currentDigest;
            anyExternalMutation.store(true, std::memory_order_relaxed);
        }
    };
    const auto flushBatch = [&]() {
        if (batchCount == 0U) {
            return;
        }
        if (workQueue == nullptr || batchCount <= 1U) {
            for (std::size_t index = 0U; index < batchCount; ++index) {
                inspectTile(*candidateBatch[index]);
            }
        } else {
            workQueue->runBatch(batchCount, [&](std::size_t index) noexcept {
                inspectTile(*candidateBatch[index]);
            });
        }
        batchCount = 0U;
    };
    for (auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        if (!entry.patch.hasActiveMobileFlow || entry.patch.lastCommittedStateDigest == 0U) {
            continue;
        }
        candidateBatch[batchCount++] = &entry.patch;
        if (batchCount == inlineTileBatchCapacity) {
            flushBatch();
        }
    }
    flushBatch();
    if (anyExternalMutation.load(std::memory_order_relaxed)) {
        store.coupledStateBufferResident = false;
    }
}

void expandCoupledWavefrontGroup(PersistentSurfaceFlowStore& store, std::vector<LocalSurfaceFlowPatch*>& groupInOut,
                                 core::WorkQueue* workQueue) {
    expandCoupledWavefrontTileGroup(store, groupInOut, workQueue);
}

void expandCoupledWavefrontGroupInArena(PersistentSurfaceFlowStore& store,
                                        frameArena::ArenaVector<LocalSurfaceFlowPatch*>& groupInOut,
                                        core::WorkQueue* workQueue) {
    expandCoupledWavefrontTileGroup(store, groupInOut, workQueue);
}

} // namespace derivean::engine::surfaceFlowPatch
