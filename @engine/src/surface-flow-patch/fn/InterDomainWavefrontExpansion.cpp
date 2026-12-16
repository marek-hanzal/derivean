#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <set>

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

} // namespace

std::uint64_t computeTileHydrodynamicStateDigest(const LocalSurfaceFlowPatch& patch) noexcept {
    std::uint64_t digest = 14695981039346656037ULL;
    for (const auto& cell : patch.state.cells) {
        mixDigestDouble(digest, cell.bedElevationMeters);
        mixDigestDouble(digest, cell.mobileDepthMeters);
        mixDigestDouble(digest, cell.accretedBedThicknessMeters);
        mixDigestDouble(digest, cell.temperatureKelvin);
    }
    for (const double discharge : patch.state.edgeUnitDischargesSquareMetersPerSecond) {
        mixDigestDouble(digest, discharge);
    }
    return digest == 0U ? 1U : digest;
}

void markCommittedTileStateDigest(LocalSurfaceFlowPatch& patch) noexcept {
    if (patch.hasActiveMobileFlow) {
        patch.lastCommittedStateDigest = computeTileHydrodynamicStateDigest(patch);
    }
}

void detectExternalPhysicalInputsInStore(PersistentSurfaceFlowStore& store) noexcept {
    for (auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        auto& patch = entry.patch;
        if (!patch.hasActiveMobileFlow || patch.lastCommittedStateDigest == 0U) {
            continue;
        }
        const std::uint64_t currentDigest = computeTileHydrodynamicStateDigest(patch);
        if (currentDigest != patch.lastCommittedStateDigest) {
            patch.hasExternalPhysicalInput = true;
            patch.lastCommittedStateDigest = currentDigest;
        }
    }
}

void expandCoupledWavefrontGroup(PersistentSurfaceFlowStore& store, std::vector<LocalSurfaceFlowPatch*>& groupInOut) {
    detectExternalPhysicalInputsInStore(store);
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

    std::set<WorldSurfaceFlowTileKey> includedKeys;
    bool groupHasInput = false;
    for (const LocalSurfaceFlowPatch* tile : groupInOut) {
        includedKeys.insert(tile->tileKey);
        groupHasInput = groupHasInput || tile->hasExternalPhysicalInput;
    }

    bool adjacentHasInput = false;
    if (!groupHasInput) {
        for (const LocalSurfaceFlowPatch* tile : groupInOut) {
            for (const TileBorderSide borderSide : allCardinalBorders) {
                const WorldSurfaceFlowTileKey neighborKey =
                    resolveCardinalNeighborTileKey(tile->tileKey, borderSide, radiusMeters, tileStrideMeters);
                if (includedKeys.contains(neighborKey)) {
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

    const std::size_t initialCount = groupInOut.size();
    for (std::size_t tileIndex = 0U; tileIndex < initialCount; ++tileIndex) {
        const LocalSurfaceFlowPatch& tile = *groupInOut[tileIndex];
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            if (includedKeys.contains(neighborKey)) {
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
            const auto neighborDomainKeys = resolveCanonicalDomainTileKeys(neighborKey, radiusMeters, tileStrideMeters);
            std::vector<LocalSurfaceFlowPatch*> toAdd;
            for (const auto& memberKey : neighborDomainKeys) {
                if (includedKeys.contains(memberKey)) {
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
                    std::abs(memberPatch.localElapsedSeconds - anchor.localElapsedSeconds) <= 1.0e-9) {
                    toAdd.push_back(&memberPatch);
                }
            }
            if (groupInOut.size() + toAdd.size() <= maximumGroupTiles) {
                for (LocalSurfaceFlowPatch* added : toAdd) {
                    added->hasExternalPhysicalInput = true;
                    includedKeys.insert(added->tileKey);
                    groupInOut.push_back(added);
                }
            }
        }
    }
    std::ranges::sort(groupInOut, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
}

} // namespace derivean::engine::surfaceFlowPatch
