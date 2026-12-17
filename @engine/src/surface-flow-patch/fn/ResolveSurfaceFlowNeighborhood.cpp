#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <set>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::vector<WetNeighborDomainTarget> packSortedDomainTargets(
    const std::map<WorldSurfaceFlowTileKey, WorldSurfaceFlowTileKey>& domainToRepresentative) {
    std::vector<WetNeighborDomainTarget> targets;
    targets.reserve(domainToRepresentative.size());
    for (const auto& [domainIdentityKey, representativeTileKey] : domainToRepresentative) {
        targets.push_back(WetNeighborDomainTarget{
            .domainIdentityKey = domainIdentityKey,
            .representativeTileKey = representativeTileKey,
        });
    }
    return targets;
}

} // namespace

std::vector<WorldSurfaceFlowTileKey> collectMooreNeighborhoodTileKeys(const WorldSurfaceFlowTileKey& centerKey,
                                                                      double planetRadiusMeters,
                                                                      double tileStrideMeters) {
    std::vector<WorldSurfaceFlowTileKey> neighborhoodKeys{centerKey};
    if (!(planetRadiusMeters > 0.0)) {
        return neighborhoodKeys;
    }
    neighborhoodKeys.reserve(9U);
    const auto neighborOf = [&](const WorldSurfaceFlowTileKey& key, TileBorderSide side) noexcept {
        return resolveCardinalNeighborTileKey(key, side, planetRadiusMeters, tileStrideMeters);
    };
    const WorldSurfaceFlowTileKey northKey = neighborOf(centerKey, TileBorderSide::North);
    const WorldSurfaceFlowTileKey southKey = neighborOf(centerKey, TileBorderSide::South);
    neighborhoodKeys.push_back(neighborOf(centerKey, TileBorderSide::West));
    neighborhoodKeys.push_back(neighborOf(centerKey, TileBorderSide::East));
    neighborhoodKeys.push_back(northKey);
    neighborhoodKeys.push_back(southKey);
    neighborhoodKeys.push_back(neighborOf(northKey, TileBorderSide::West));
    neighborhoodKeys.push_back(neighborOf(northKey, TileBorderSide::East));
    neighborhoodKeys.push_back(neighborOf(southKey, TileBorderSide::West));
    neighborhoodKeys.push_back(neighborOf(southKey, TileBorderSide::East));
    std::ranges::sort(neighborhoodKeys);
    const auto uniqueRange = std::ranges::unique(neighborhoodKeys);
    neighborhoodKeys.erase(uniqueRange.begin(), uniqueRange.end());
    return neighborhoodKeys;
}

bool isLocalizedFluidPatchRegion(const LocalSurfaceFlowPatch& activePatch,
                                 std::span<const WorldSurfaceFlowTileKey> canonicalDomainKeys,
                                 std::size_t activeDomainTileCount) noexcept {
    if (!activePatch.hasActiveMobileFlow) {
        return true;
    }
    const std::size_t totalCells =
        static_cast<std::size_t>(activePatch.gridSideCells) * static_cast<std::size_t>(activePatch.gridSideCells);
    if (activeDomainTileCount < canonicalDomainKeys.size() ||
        (totalCells > 0U && static_cast<std::size_t>(activePatch.wetCellCount) < totalCells)) {
        return true;
    }
    // Also treat an all-wet interior tile as a localized shoreline neighborhood whenever dry rock appears inside its
    // 256 m neighborhood base overlay (e.g. standing 24 m inside a lava lake next to an inter-domain shoreline seam).
    const auto& depths = activePatch.neighborhoodBaseOverlay.mobileDepthMeters;
    const float wettingThresholdMeters = static_cast<float>(simulation::surfaceFlow::defaultWettingThresholdMeters);
    for (std::size_t index = 0U; index < depths.size(); index += 4U) {
        if (!(depths[index] > wettingThresholdMeters)) {
            return true;
        }
    }
    return false;
}

std::vector<WetNeighborDomainTarget> collectWetNeighborDomainKeysFromBaseOverlay(
    const LocalSurfaceFlowPatch& patch, const WorldSurfaceFlowTileKey& excludedDomainIdentityKey) {
    std::map<WorldSurfaceFlowTileKey, WorldSurfaceFlowTileKey> domainToRepresentativeTile;
    const auto& overlay = patch.neighborhoodBaseOverlay;
    const std::uint32_t snapshotSide = overlay.gridSideCells;
    const std::size_t expectedCells = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    if (snapshotSide < 2U || !(patch.planetRadiusMeters > 0.0) || !(overlay.cellSpacingMeters > 0.0) ||
        overlay.mobileDepthMeters.size() != expectedCells) {
        return {};
    }

    const double spacing = overlay.cellSpacingMeters;
    const double halfExtent = 0.5 * static_cast<double>(snapshotSide) * spacing;
    const double radiusMeters = patch.planetRadiusMeters;
    const float wettingThresholdMeters = static_cast<float>(simulation::surfaceFlow::defaultWettingThresholdMeters);

    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        const std::size_t rowOffset = static_cast<std::size_t>(row) * snapshotSide;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            if (!(overlay.mobileDepthMeters[rowOffset + column] > wettingThresholdMeters)) {
                continue;
            }
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / radiusMeters) +
                               patch.southAxisUnit * (localSouth / radiusMeters));
            const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                patch.sourceRunIdentity, patch.sourceMatterRevision, direction, radiusMeters);
            const WorldSurfaceFlowTileKey ownerDomainKey = canonicalDomainIdentityKey(ownerKey, radiusMeters);
            if (ownerDomainKey != excludedDomainIdentityKey) {
                domainToRepresentativeTile.try_emplace(ownerDomainKey, ownerKey);
            }
        }
    }
    return packSortedDomainTargets(domainToRepresentativeTile);
}

std::vector<WetNeighborDomainTarget> detectWetMooreNeighborDomainsForDryPatch(const PersistentSurfaceFlowStore& store,
                                                                              LocalSurfaceFlowPatch& dryPatch,
                                                                              const planetRun::Snapshot& planetSnapshot,
                                                                              double planetRadiusMeters) {
    std::map<WorldSurfaceFlowTileKey, WorldSurfaceFlowTileKey> wetDomains;
    if (!dryPatch.usesCubeFaceLattice || !(planetRadiusMeters > 0.0)) {
        return {};
    }

    for (const auto& neighborKey : collectMooreNeighborhoodTileKeys(dryPatch.tileKey, planetRadiusMeters)) {
        if (neighborKey == dryPatch.tileKey) {
            continue;
        }
        if (const auto hotIterator = store.tiles.find(neighborKey); hotIterator != store.tiles.end()) {
            if (hotIterator->second.patch.hasActiveMobileFlow) {
                wetDomains.try_emplace(canonicalDomainIdentityKey(neighborKey, planetRadiusMeters), neighborKey);
            }
        } else if (store.archivedTiles.contains(neighborKey)) {
            wetDomains.try_emplace(canonicalDomainIdentityKey(neighborKey, planetRadiusMeters), neighborKey);
        }
    }
    if (dryPatch.neighborhoodFluidProbeCompleted || !planetSnapshot.sample || !planetSnapshot.sample->matter ||
        !planetSnapshot.sample->matter->grid) {
        return packSortedDomainTargets(wetDomains);
    }
    dryPatch.neighborhoodFluidProbeCompleted = true;

    const auto authoritativeElevation = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot);
    std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeElevationHint = std::numeric_limits<std::uint32_t>::max();
    const auto directionAtOffset = [&](double eastMeters, double southMeters) noexcept {
        return glm::normalize(dryPatch.centerDirectionUnit + dryPatch.eastAxisUnit * (eastMeters / planetRadiusMeters) +
                              dryPatch.southAxisUnit * (southMeters / planetRadiusMeters));
    };

    bool anyPotentialFluidNearby = authoritativeElevation.hasAnyPotentialCascadeMobileFluid ||
                                   (planetSnapshot.crustalSurface != nullptr &&
                                    !planetSnapshot.crustalSurface->pendingMobileSurfaceFluid.cells.empty());
    if (!anyPotentialFluidNearby) {
        constexpr std::array<glm::dvec2, 5U> cornerProbesMeters{
            {{0.0, 0.0}, {-124.0, -124.0}, {124.0, -124.0}, {-124.0, 124.0}, {124.0, 124.0}}};
        for (const glm::dvec2 offsetMeters : cornerProbesMeters) {
            const AuthoritativeFlowColumnData sampled = sampleAuthoritativeFlowColumnAtDirection(
                planetSnapshot, directionAtOffset(offsetMeters.x, offsetMeters.y), hint, columnCache);
            if (sampled.valid &&
                sampled.availableLiquidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                anyPotentialFluidNearby = true;
                break;
            }
        }
    }
    if (!anyPotentialFluidNearby) {
        return packSortedDomainTargets(wetDomains);
    }

    for (int southStep = -12; southStep <= 12; ++southStep) {
        const double localSouth = static_cast<double>(southStep) * 10.0;
        for (int eastStep = -12; eastStep <= 12; ++eastStep) {
            const double localEast = static_cast<double>(eastStep) * 10.0;
            if (std::abs(localEast) <= 62.0 && std::abs(localSouth) <= 62.0) {
                continue;
            }
            const glm::dvec3 direction = directionAtOffset(localEast, localSouth);
            AuthoritativeFlowColumnData sampled =
                sampleAuthoritativeFlowColumnAtDirection(planetSnapshot, direction, hint, columnCache);
            if (!sampled.valid) {
                continue;
            }
            applyAuthoritativeElevationAndCascadeMeltToFlowColumn(authoritativeElevation, direction,
                                                                  authoritativeElevationHint, sampled, &planetSnapshot);
            if (evaluateInitialMobileLayerSample(sampled).mobileDepthMeters >
                simulation::surfaceFlow::defaultWettingThresholdMeters) {
                const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                    dryPatch.sourceRunIdentity, dryPatch.sourceMatterRevision, direction, planetRadiusMeters);
                if (ownerKey != dryPatch.tileKey) {
                    wetDomains.try_emplace(canonicalDomainIdentityKey(ownerKey, planetRadiusMeters), ownerKey);
                }
            }
        }
    }
    return packSortedDomainTargets(wetDomains);
}

std::vector<std::vector<LocalSurfaceFlowPatch*>> collectSynchronizedNeighborhoodWetDomainGroups(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch) {
    std::vector<std::vector<LocalSurfaceFlowPatch*>> groups;
    if (!activePatch.usesCubeFaceLattice || !(activePatch.planetRadiusMeters > 0.0)) {
        return groups;
    }
    const double radiusMeters = activePatch.planetRadiusMeters;
    const std::uint64_t targetSubsteps = activePatch.completedCanonicalSubsteps;
    std::set<WorldSurfaceFlowTileKey> candidateDomainKeys;
    for (const auto& neighborKey : collectMooreNeighborhoodTileKeys(activePatch.tileKey, radiusMeters)) {
        const auto iterator = store.tiles.find(neighborKey);
        if (iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow &&
            iterator->second.patch.completedCanonicalSubsteps == targetSubsteps) {
            candidateDomainKeys.insert(canonicalDomainIdentityKey(neighborKey, radiusMeters));
        }
    }
    for (const auto& domainIdentityKey : candidateDomainKeys) {
        std::vector<LocalSurfaceFlowPatch*> domainGroup;
        for (const auto& memberKey : resolveCanonicalDomainTileKeys(domainIdentityKey, radiusMeters)) {
            if (const auto iterator = store.tiles.find(memberKey); iterator != store.tiles.end()) {
                auto& candidate = iterator->second.patch;
                if (candidate.hasActiveMobileFlow && candidate.usesCubeFaceLattice && candidate.sharedGraph &&
                    candidate.gridSideCells == activePatch.gridSideCells &&
                    candidate.completedCanonicalSubsteps == targetSubsteps) {
                    domainGroup.push_back(&candidate);
                }
            }
        }
        if (!domainGroup.empty()) {
            std::ranges::sort(domainGroup, [](const auto* first, const auto* second) noexcept {
                return first->tileKey < second->tileKey;
            });
            groups.push_back(std::move(domainGroup));
        }
    }
    return groups;
}

} // namespace derivean::engine::surfaceFlowPatch
