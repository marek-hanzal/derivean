#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] OwnerTileReadView resolveSynchronizedOwnerTile(const PersistentSurfaceFlowStore& store,
                                                             const LocalSurfaceFlowPatch& activePatch,
                                                             const WorldSurfaceFlowTileKey& ownerKey) noexcept {
    if (ownerKey == activePatch.tileKey) {
        return OwnerTileReadView{.hotPatch = &activePatch};
    }
    // Read strictly within activePatch's canonical coupled domain for 0.000000 m camera-route overlay stability.
    if (!areTilesInSameCanonicalDomain(ownerKey, activePatch.tileKey, activePatch.planetRadiusMeters)) {
        return {};
    }
    const double targetElapsed = activePatch.localElapsedSeconds;
    if (const auto hotIterator = store.tiles.find(ownerKey); hotIterator != store.tiles.end()) {
        const auto& candidate = hotIterator->second.patch;
        if (candidate.hasActiveMobileFlow && std::abs(candidate.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.hotPatch = &candidate};
        }
        return {};
    }
    if (const auto coldIterator = store.archivedTiles.find(ownerKey); coldIterator != store.archivedTiles.end()) {
        const auto& archived = coldIterator->second;
        if (archived.gridSideCells >= 2U && std::abs(archived.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.archivedState = &archived};
        }
    }
    return {};
}

void writeOverlayCellToSnapshot(surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot, std::size_t index,
                                const SampledCellOverlay& sampled, double& minimumElevationInOut,
                                double& maximumElevationInOut) noexcept {
    snapshot.surfaceElevationMeters[index] = sampled.surfaceElevationMeters;
    snapshot.temperatureKelvin[index] = sampled.temperatureKelvin;
    snapshot.liquidMassFraction[index] = sampled.liquidMassFraction;
    snapshot.mobileDepthMeters[index] = sampled.mobileDepthMeters;
    snapshot.accretedBedThicknessMeters[index] = sampled.accretedBedThicknessMeters;
    snapshot.matteAlbedoRgb[index] = sampled.matteAlbedoRgb;
    minimumElevationInOut = std::min(minimumElevationInOut, sampled.surfaceElevationMeters);
    maximumElevationInOut = std::max(maximumElevationInOut, sampled.surfaceElevationMeters);
}

} // namespace

std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishPersistentSurfaceFlowNeighborhoodSnapshot(
    const PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch, std::uint64_t explicitPatchRevision) {
    if (!activePatch.hasActiveMobileFlow) {
        activePatch.snapshot.reset();
        return nullptr;
    }
    if (!activePatch.usesCubeFaceLattice) {
        return publishLocalSurfaceFlowSnapshot(activePatch, explicitPatchRevision);
    }

    const std::uint32_t snapshotSide = defaultLocalFlowSnapshotGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    auto snapshot = allocateLocalSurfaceFlowSnapshotBuffer(activePatch, snapshotSide, explicitPatchRevision);
    const double spacing = activePatch.cellSpacingMeters;
    const double halfExtent = snapshot->halfExtentMeters;
    const double radiusMeters = activePatch.planetRadiusMeters;

    // Pre-resolve the 3 x 3 same-face canonical neighborhood once so the inner loop performs zero map lookups.
    std::array<OwnerTileReadView, 9> localNeighborhood{};
    for (int slot = 0; slot < 9; ++slot) {
        WorldSurfaceFlowTileKey neighborKey = activePatch.tileKey;
        neighborKey.tileHorizontalIndex += (slot % 3) - 1;
        neighborKey.tileVerticalIndex += (slot / 3) - 1;
        localNeighborhood[static_cast<std::size_t>(slot)] =
            resolveSynchronizedOwnerTile(store, activePatch, neighborKey);
    }

    const bool hasBaseOverlay = activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.size() == cellCount;
    populateActiveSurfaceFlowSnapshotTelemetry(activePatch, *snapshot);
    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();
    const double innerRingRadius = std::max(0.0, halfExtent - snapshot->edgeBlendMarginMeters);
    const double innerRingSquared = innerRingRadius * innerRingRadius;
    const double outerRingSquared = halfExtent * halfExtent;
    double outerRingSkinSumKelvin = 0.0;
    std::size_t outerRingWetCount = 0U;
    std::vector<std::uint32_t> deferredBaseOverlayCells;

    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(activePatch.centerDirectionUnit + activePatch.eastAxisUnit * (localEast / radiusMeters) +
                               activePatch.southAxisUnit * (localSouth / radiusMeters));
            const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                activePatch.sourceRunIdentity, activePatch.sourceMatterRevision, direction, radiusMeters);
            const std::int64_t deltaHorizontal = ownerKey.tileHorizontalIndex - activePatch.tileKey.tileHorizontalIndex;
            const std::int64_t deltaVertical = ownerKey.tileVerticalIndex - activePatch.tileKey.tileVerticalIndex;
            const bool insideLocalNeighborhood = ownerKey.cubeFaceIndex == activePatch.tileKey.cubeFaceIndex &&
                                                 deltaHorizontal >= -1 && deltaHorizontal <= 1 && deltaVertical >= -1 &&
                                                 deltaVertical <= 1;
            const OwnerTileReadView ownerView =
                insideLocalNeighborhood
                    ? localNeighborhood[static_cast<std::size_t>((deltaVertical + 1) * 3 + (deltaHorizontal + 1))]
                    : resolveSynchronizedOwnerTile(store, activePatch, ownerKey);

            SampledCellOverlay sampled{};
            double horizontalFraction = 0.0;
            double verticalFraction = 0.0;
            if ((ownerView.hotPatch != nullptr || ownerView.archivedState != nullptr) &&
                projectDirectionOntoWorldSurfaceFlowTile(ownerKey, direction, radiusMeters, horizontalFraction,
                                                         verticalFraction)) {
                sampled = sampleOwnerTileBilinear(ownerView, horizontalFraction, verticalFraction);
                const double radiusSquared = localEast * localEast + localSouth * localSouth;
                if (radiusSquared >= innerRingSquared && radiusSquared <= outerRingSquared &&
                    sampled.mobileDepthMeters > 0.05f && sampled.liquidMassFraction > 0.1f) {
                    outerRingSkinSumKelvin += static_cast<double>(sampled.temperatureKelvin);
                    ++outerRingWetCount;
                }
            } else if (hasBaseOverlay) {
                deferredBaseOverlayCells.push_back(static_cast<std::uint32_t>(index));
                continue;
            } else if (projectDirectionOntoWorldSurfaceFlowTile(activePatch.tileKey, direction, radiusMeters,
                                                                horizontalFraction, verticalFraction)) {
                sampled = sampleOwnerTileBilinear({&activePatch, nullptr}, horizontalFraction, verticalFraction);
            }
            writeOverlayCellToSnapshot(*snapshot, index, sampled, minimumElevation, maximumElevation);
        }
    }

    // Use the area-weighted wet perimeter mean rather than the midpoint of extremes so localized wave-crest
    // spikes cannot elevate the distant cooled ocean horizon while keeping the perimeter transition smooth.
    if (outerRingWetCount > 0U && snapshot->ambientSkinReferenceBulkKelvin > 0.0) {
        snapshot->ambientSkinTemperatureKelvin =
            std::clamp(outerRingSkinSumKelvin / static_cast<double>(outerRingWetCount), 1.0,
                       snapshot->ambientSkinReferenceBulkKelvin);
    }
    if (hasBaseOverlay && !deferredBaseOverlayCells.empty()) {
        const auto& base = activePatch.neighborhoodBaseOverlay;
        for (const std::uint32_t rawIndex : deferredBaseOverlayCells) {
            const std::size_t index = rawIndex;
            const std::size_t cellRow = index / snapshotSide;
            const std::size_t cellColumn = index % snapshotSide;
            const double localEast = (static_cast<double>(cellColumn) + 0.5) * spacing - halfExtent;
            const double localSouth = (static_cast<double>(cellRow) + 0.5) * spacing - halfExtent;
            SampledCellOverlay sampled{base.surfaceElevationMeters[index],
                                       base.temperatureKelvin[index],
                                       base.liquidMassFraction[index],
                                       base.mobileDepthMeters[index],
                                       0.0f,
                                       base.matteAlbedoRgb[index]};
            blendUnvisitedNeighborhoodApronCell(activePatch, *snapshot, localEast, localSouth,
                                                sampled.surfaceElevationMeters, sampled.temperatureKelvin,
                                                sampled.surfaceElevationMeters, sampled.temperatureKelvin);
            writeOverlayCellToSnapshot(*snapshot, index, sampled, minimumElevation, maximumElevation);
        }
    }
    snapshot->minimumElevationMeters = minimumElevation;
    snapshot->maximumElevationMeters = maximumElevation;
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
