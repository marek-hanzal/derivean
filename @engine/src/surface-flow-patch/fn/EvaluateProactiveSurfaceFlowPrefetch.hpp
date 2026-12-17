#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Proactive walk/cruise prefetch horizon [s] ahead of an inter-domain boundary.
// At 12 m/s walking speed, 12 s yields 144 m lead distance before crossing the boundary plus 64 m inside the
// outgoing tile's 128 m snapshot radius (~17.3 s total lead time), keeping handoffs well inside the covered disc.
inline constexpr double proactivePrefetchLookaheadSeconds = 12.0;
inline constexpr double proactivePrefetchMinimumLookaheadMeters = 64.0;
inline constexpr double proactivePrefetchMaximumLookaheadMeters = 160.0;
inline constexpr double proactivePrefetchBorderProximityMeters = 56.0;
inline constexpr double proactivePrefetchKeepWarmLagSeconds = 0.50;

struct ProactiveSurfaceFlowPrefetchDecision {
    bool shouldRequestPrefetch = false;
    WorldSurfaceFlowTileKey targetTileKey{};
    WorldSurfaceFlowTileKey targetDomainIdentityKey{};
    double distanceToBoundaryMeters = 0.0;
};

[[nodiscard]] inline bool isTileHotAndUpToDateInStore(const PersistentSurfaceFlowStore& store,
                                                      const WorldSurfaceFlowTileKey& tileKey,
                                                      double sessionElapsedSeconds) noexcept {
    const auto hotIterator = store.tiles.find(tileKey);
    if (hotIterator == store.tiles.end()) {
        return false;
    }
    const auto& patch = hotIterator->second.patch;
    return (!patch.hasActiveMobileFlow && !patch.hasActiveNeighborhoodFlow) ||
           std::abs(sessionElapsedSeconds - patch.localElapsedSeconds) <= synchronousCatchUpThresholdSeconds;
}

// Evaluates whether the player is approaching an inter-domain boundary whose adjacent canonical coupled domain
// should be prefetched asynchronously in the background before the player crosses out of the active domain.
[[nodiscard]] inline ProactiveSurfaceFlowPrefetchDecision evaluateProactiveSurfaceFlowPrefetch(
    const PersistentSurfaceFlowStore& store, glm::dvec3 currentDirectionUnit, glm::dvec3 movementTangentUnit,
    double horizontalSpeedMetersPerSecond, double planetRadiusMeters) noexcept {
    const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || !activePatch->hasActiveMobileFlow || !activePatch->usesCubeFaceLattice ||
        !(planetRadiusMeters > 0.0) || store.sessionElapsedSeconds <= synchronousCatchUpThresholdSeconds) {
        return {};
    }

    const double directionLength = glm::length(currentDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return {};
    }
    const glm::dvec3 normalizedDirection = currentDirectionUnit / directionLength;
    const WorldSurfaceFlowTileKey currentTileKey = quantizeWorldSurfaceFlowTileKey(
        store.sourceRunIdentity, store.sourceMatterRevision, normalizedDirection, planetRadiusMeters);
    const WorldSurfaceFlowTileKey activeDomainKey =
        canonicalDomainIdentityKey(activePatch->tileKey, planetRadiusMeters);
    if (canonicalDomainIdentityKey(currentTileKey, planetRadiusMeters) != activeDomainKey) {
        return {};
    }

    const double movementLength = glm::length(movementTangentUnit);
    const bool hasMovementDirection = std::isfinite(horizontalSpeedMetersPerSecond) &&
                                      horizontalSpeedMetersPerSecond > 0.25 && std::isfinite(movementLength) &&
                                      movementLength > 0.5;
    const glm::dvec3 normalizedMovement =
        hasMovementDirection ? (movementTangentUnit / movementLength) : glm::dvec3{0.0, 0.0, 0.0};

    // 1. Primary velocity-directed lookahead probe: finds the exact first adjacent domain ahead along motion.
    if (hasMovementDirection) {
        const double lookaheadMeters =
            std::clamp(horizontalSpeedMetersPerSecond * proactivePrefetchLookaheadSeconds,
                       proactivePrefetchMinimumLookaheadMeters, proactivePrefetchMaximumLookaheadMeters);
        const std::array<double, 3U> probeDistancesMeters{
            0.35 * lookaheadMeters,
            0.70 * lookaheadMeters,
            lookaheadMeters,
        };
        for (const double probeMeters : probeDistancesMeters) {
            const glm::dvec3 probeDirection =
                glm::normalize(normalizedDirection + normalizedMovement * (probeMeters / planetRadiusMeters));
            const WorldSurfaceFlowTileKey probeTileKey = quantizeWorldSurfaceFlowTileKey(
                store.sourceRunIdentity, store.sourceMatterRevision, probeDirection, planetRadiusMeters);
            const WorldSurfaceFlowTileKey probeDomainKey = canonicalDomainIdentityKey(probeTileKey, planetRadiusMeters);
            if (probeDomainKey == activeDomainKey) {
                continue;
            }
            if (isTileHotAndUpToDateInStore(store, probeTileKey, store.sessionElapsedSeconds)) {
                return {};
            }
            return ProactiveSurfaceFlowPrefetchDecision{
                .shouldRequestPrefetch = true,
                .targetTileKey = probeTileKey,
                .targetDomainIdentityKey = probeDomainKey,
                .distanceToBoundaryMeters = probeMeters,
            };
        }
    }

    // 2. Border-proximity fallback for slow creeping near an inter-domain seam without retreating away from it.
    double horizontalFraction = 0.5;
    double verticalFraction = 0.5;
    if (!projectDirectionOntoWorldSurfaceFlowTile(currentTileKey, normalizedDirection, planetRadiusMeters,
                                                  horizontalFraction, verticalFraction)) {
        return {};
    }
    glm::dvec3 tileEastAxis{};
    glm::dvec3 tileSouthAxis{};
    buildCanonicalWorldTileTangentFrame(currentTileKey, normalizedDirection, tileEastAxis, tileSouthAxis);

    struct BorderProbe {
        TileBorderSide side;
        double distanceMeters;
        glm::dvec3 outwardTangent;
    };

    const double tileStride = defaultLocalFlowWorldTileStrideMeters;
    const std::array<BorderProbe, 4U> borders{{
        {TileBorderSide::West, std::clamp(horizontalFraction, 0.0, 1.0) * tileStride, -tileEastAxis},
        {TileBorderSide::East, std::clamp(1.0 - horizontalFraction, 0.0, 1.0) * tileStride, tileEastAxis},
        {TileBorderSide::North, std::clamp(verticalFraction, 0.0, 1.0) * tileStride, -tileSouthAxis},
        {TileBorderSide::South, std::clamp(1.0 - verticalFraction, 0.0, 1.0) * tileStride, tileSouthAxis},
    }};

    ProactiveSurfaceFlowPrefetchDecision bestDecision{};
    double bestDistanceMeters = proactivePrefetchBorderProximityMeters + 1.0;
    for (const BorderProbe& border : borders) {
        if (border.distanceMeters > proactivePrefetchBorderProximityMeters ||
            border.distanceMeters >= bestDistanceMeters) {
            continue;
        }
        if (hasMovementDirection && glm::dot(normalizedMovement, border.outwardTangent) < -0.15) {
            continue;
        }
        const WorldSurfaceFlowTileKey neighborKey =
            resolveCardinalNeighborTileKey(currentTileKey, border.side, planetRadiusMeters);
        const WorldSurfaceFlowTileKey neighborDomainKey = canonicalDomainIdentityKey(neighborKey, planetRadiusMeters);
        if (neighborDomainKey == activeDomainKey ||
            isTileHotAndUpToDateInStore(store, neighborKey, store.sessionElapsedSeconds)) {
            continue;
        }
        bestDistanceMeters = border.distanceMeters;
        bestDecision = ProactiveSurfaceFlowPrefetchDecision{
            .shouldRequestPrefetch = true,
            .targetTileKey = neighborKey,
            .targetDomainIdentityKey = neighborDomainKey,
            .distanceToBoundaryMeters = border.distanceMeters,
        };
    }
    return bestDecision;
}

} // namespace derivean::engine::surfaceFlowPatch
