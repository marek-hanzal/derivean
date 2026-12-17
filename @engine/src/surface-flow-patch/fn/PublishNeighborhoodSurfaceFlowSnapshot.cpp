// Cohesive neighborhood surface-flow snapshot publisher (343 lines): builds and caches static bilinear gather
// tables across active tile + neighbors, precomputes owner cell overlays/albedos once, and publishes in parallel.
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::uint32_t snapshotParallelRowsPerStrip = 8U;

[[nodiscard]] OwnerTileReadView resolveSynchronizedOwnerTile(const PersistentSurfaceFlowStore& store,
                                                             const LocalSurfaceFlowPatch& activePatch,
                                                             const WorldSurfaceFlowTileKey& ownerKey) noexcept {
    if (ownerKey == activePatch.tileKey) {
        return activePatch.hasActiveMobileFlow ? OwnerTileReadView{.hotPatch = &activePatch} : OwnerTileReadView{};
    }
    const double targetElapsed = activePatch.localElapsedSeconds;
    const std::uint64_t targetSubsteps = activePatch.completedCanonicalSubsteps;
    if (const auto hotIterator = store.tiles.find(ownerKey); hotIterator != store.tiles.end()) {
        const auto& candidate = hotIterator->second.patch;
        if (candidate.hasActiveMobileFlow && candidate.completedCanonicalSubsteps == targetSubsteps &&
            std::abs(candidate.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.hotPatch = &candidate};
        }
        return {};
    }
    if (const auto coldIterator = store.archivedTiles.find(ownerKey); coldIterator != store.archivedTiles.end()) {
        const auto& archived = coldIterator->second;
        if (archived.gridSideCells >= 2U && archived.completedCanonicalSubsteps == targetSubsteps &&
            std::abs(archived.localElapsedSeconds - targetElapsed) <= 1.0e-6) {
            return OwnerTileReadView{.archivedState = &archived};
        }
    }
    return {};
}

[[nodiscard]] std::uint16_t findOrInsertOwnerSlot(std::vector<WorldSurfaceFlowTileKey>& ownerKeys,
                                                  const WorldSurfaceFlowTileKey& key) {
    for (std::size_t index = 0U; index < ownerKeys.size(); ++index) {
        if (ownerKeys[index] == key) {
            return static_cast<std::uint16_t>(index);
        }
    }
    ownerKeys.push_back(key);
    return static_cast<std::uint16_t>(ownerKeys.size() - 1U);
}

void ensureNeighborhoodSnapshotGatherTable(LocalSurfaceFlowPatch& activePatch, std::uint32_t snapshotSide,
                                           double halfExtentMeters) {
    auto& table = activePatch.neighborhoodGatherTable;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    if (table.activeTileKey == activePatch.tileKey && table.snapshotSideCells == snapshotSide &&
        table.tileGridSideCells == activePatch.gridSideCells &&
        table.cellSpacingMeters == activePatch.cellSpacingMeters &&
        table.planetRadiusMeters == activePatch.planetRadiusMeters && table.cells.size() == cellCount &&
        !table.ownerTileKeys.empty()) {
        return;
    }

    table.activeTileKey = activePatch.tileKey;
    table.snapshotSideCells = snapshotSide;
    table.tileGridSideCells = activePatch.gridSideCells;
    table.cellSpacingMeters = activePatch.cellSpacingMeters;
    table.planetRadiusMeters = activePatch.planetRadiusMeters;
    table.ownerTileKeys.clear();
    table.ownerTileKeys.reserve(16U);
    table.ownerTileKeys.push_back(activePatch.tileKey);
    table.cells.resize(cellCount);

    const std::uint32_t tileSide = activePatch.gridSideCells;
    const double tileSideDouble = static_cast<double>(tileSide);
    const double spacing = activePatch.cellSpacingMeters;
    const double radiusMeters = activePatch.planetRadiusMeters;
    const std::size_t stride = tileSide;

    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtentMeters;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtentMeters;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(activePatch.centerDirectionUnit + activePatch.eastAxisUnit * (localEast / radiusMeters) +
                               activePatch.southAxisUnit * (localSouth / radiusMeters));
            const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                activePatch.sourceRunIdentity, activePatch.sourceMatterRevision, direction, radiusMeters);
            const std::uint16_t slotIndex = findOrInsertOwnerSlot(table.ownerTileKeys, ownerKey);

            double horizontalFraction = 0.0;
            double verticalFraction = 0.0;
            NeighborhoodSnapshotGatherCell entry{};
            entry.ownerSlotIndex = slotIndex;
            if (projectDirectionOntoWorldSurfaceFlowTile(ownerKey, direction, radiusMeters, horizontalFraction,
                                                         verticalFraction)) {
                const double continuousColumn =
                    std::clamp(horizontalFraction * tileSideDouble - 0.5, 0.0, tileSideDouble - 1.0);
                const double continuousRow =
                    std::clamp(verticalFraction * tileSideDouble - 0.5, 0.0, tileSideDouble - 1.0);
                const std::size_t firstColumn = static_cast<std::size_t>(continuousColumn);
                const std::size_t firstRow = static_cast<std::size_t>(continuousRow);
                const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(tileSide - 1U));
                const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(tileSide - 1U));
                entry.northWestCellIndex = static_cast<std::uint16_t>(firstRow * stride + firstColumn);
                entry.northEastCellIndex = static_cast<std::uint16_t>(firstRow * stride + secondColumn);
                entry.southWestCellIndex = static_cast<std::uint16_t>(secondRow * stride + firstColumn);
                entry.southEastCellIndex = static_cast<std::uint16_t>(secondRow * stride + secondColumn);
                entry.weightEast = continuousColumn - static_cast<double>(firstColumn);
                entry.weightSouth = continuousRow - static_cast<double>(firstRow);
                entry.singleTap = (entry.weightEast == 0.0 && entry.weightSouth == 0.0) ? 1U : 0U;
                entry.validOwnerProjection = 1U;
            }
            table.cells[index] = entry;
        }
    }
}

[[nodiscard]] SampledCellOverlay gatherOverlayFromPrecomputedOwner(
    const PrecomputedOwnerOverlayCell* ownerCells, const NeighborhoodSnapshotGatherCell& gatherCell) noexcept {
    const auto& northWest = ownerCells[gatherCell.northWestCellIndex];
    if (gatherCell.singleTap != 0U) {
        return SampledCellOverlay{
            .surfaceElevationMeters = northWest.surfaceElevationMeters,
            .temperatureKelvin = northWest.temperatureKelvin,
            .bulkTemperatureKelvin = northWest.bulkTemperatureKelvin,
            .liquidMassFraction = northWest.liquidMassFraction,
            .mobileDepthMeters = northWest.mobileDepthMeters,
            .accretedBedThicknessMeters = northWest.accretedBedThicknessMeters,
            .matteAlbedoRgb = northWest.matteAlbedoRgb,
        };
    }
    const auto& northEast = ownerCells[gatherCell.northEastCellIndex];
    const auto& southWest = ownerCells[gatherCell.southWestCellIndex];
    const auto& southEast = ownerCells[gatherCell.southEastCellIndex];
    const double weightEast = gatherCell.weightEast;
    const double weightSouth = gatherCell.weightSouth;
    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    return SampledCellOverlay{
        .surfaceElevationMeters =
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::surfaceElevationMeters),
        .temperatureKelvin = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::temperatureKelvin)),
        .bulkTemperatureKelvin = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::bulkTemperatureKelvin)),
        .liquidMassFraction = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::liquidMassFraction)),
        .mobileDepthMeters = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::mobileDepthMeters)),
        .accretedBedThicknessMeters = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::accretedBedThicknessMeters)),
        .matteAlbedoRgb = static_cast<float>(weightNorthWest) * northWest.matteAlbedoRgb +
                          static_cast<float>(weightNorthEast) * northEast.matteAlbedoRgb +
                          static_cast<float>(weightSouthWest) * southWest.matteAlbedoRgb +
                          static_cast<float>(weightSouthEast) * southEast.matteAlbedoRgb,
    };
}

} // namespace

std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishPersistentSurfaceFlowNeighborhoodSnapshot(
    const PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch, std::uint64_t explicitPatchRevision,
    core::WorkQueue* workQueue) {
    if (!activePatch.hasActiveMobileFlow && !activePatch.hasActiveNeighborhoodFlow) {
        activePatch.snapshot.reset();
        return nullptr;
    }
    if (!activePatch.usesCubeFaceLattice) {
        return activePatch.hasActiveMobileFlow ? publishLocalSurfaceFlowSnapshot(activePatch, explicitPatchRevision)
                                               : nullptr;
    }

    const std::uint32_t snapshotSide = defaultLocalFlowSnapshotGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    auto snapshot = allocateLocalSurfaceFlowSnapshotBuffer(activePatch, snapshotSide, explicitPatchRevision);
    const double spacing = activePatch.cellSpacingMeters;
    const double halfExtent = snapshot->halfExtentMeters;
    const double radiusMeters = activePatch.planetRadiusMeters;

    ensureNeighborhoodSnapshotGatherTable(activePatch, snapshotSide, halfExtent);
    auto& table = activePatch.neighborhoodGatherTable;
    const std::size_t ownerSlotCount = table.ownerTileKeys.size();
    const std::size_t cellsPerTile =
        static_cast<std::size_t>(activePatch.gridSideCells) * static_cast<std::size_t>(activePatch.gridSideCells);

    std::vector<OwnerTileReadView> ownerViews(ownerSlotCount);
    std::vector<std::size_t> presentOwnerSlots;
    presentOwnerSlots.reserve(ownerSlotCount);
    std::vector<std::size_t> ownerOverlayOffsets(ownerSlotCount, std::numeric_limits<std::size_t>::max());
    const LocalSurfaceFlowPatch* referenceWetPatch = activePatch.hasActiveMobileFlow ? &activePatch : nullptr;
    for (std::size_t slot = 0U; slot < ownerSlotCount; ++slot) {
        ownerViews[slot] = resolveSynchronizedOwnerTile(store, activePatch, table.ownerTileKeys[slot]);
        if (ownerViews[slot].hotPatch != nullptr || ownerViews[slot].archivedState != nullptr) {
            ownerOverlayOffsets[slot] = presentOwnerSlots.size() * cellsPerTile;
            presentOwnerSlots.push_back(slot);
            if (referenceWetPatch == nullptr && ownerViews[slot].hotPatch != nullptr) {
                referenceWetPatch = ownerViews[slot].hotPatch;
            }
        }
    }
    if (presentOwnerSlots.empty()) {
        activePatch.snapshot.reset();
        return nullptr;
    }

    table.ownerOverlayScratch.resize(presentOwnerSlots.size() * cellsPerTile);
    constexpr std::size_t overlayStripsPerOwner = 4U;
    const std::size_t totalOverlayTasks = presentOwnerSlots.size() * overlayStripsPerOwner;
    const auto buildOwnerOverlayStrip = [&](std::size_t taskIndex) noexcept {
        const std::size_t presentIndex = taskIndex / overlayStripsPerOwner;
        const std::size_t stripIndex = taskIndex % overlayStripsPerOwner;
        const std::size_t slot = presentOwnerSlots[presentIndex];
        const OwnerTileReadView& view = ownerViews[slot];
        const std::size_t beginCell = (stripIndex * cellsPerTile) / overlayStripsPerOwner;
        const std::size_t endCell = ((stripIndex + 1U) * cellsPerTile) / overlayStripsPerOwner;
        PrecomputedOwnerOverlayCell* destination = table.ownerOverlayScratch.data() + ownerOverlayOffsets[slot];
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const SampledCellOverlay overlay = readOwnerCellOverlay(view, cellIndex);
            destination[cellIndex] = PrecomputedOwnerOverlayCell{
                .surfaceElevationMeters = overlay.surfaceElevationMeters,
                .temperatureKelvin = overlay.temperatureKelvin,
                .bulkTemperatureKelvin = overlay.bulkTemperatureKelvin,
                .liquidMassFraction = overlay.liquidMassFraction,
                .mobileDepthMeters = overlay.mobileDepthMeters,
                .accretedBedThicknessMeters = overlay.accretedBedThicknessMeters,
                .matteAlbedoRgb = overlay.matteAlbedoRgb,
            };
        }
    };
    if (workQueue == nullptr || totalOverlayTasks <= 1U) {
        for (std::size_t taskIndex = 0U; taskIndex < totalOverlayTasks; ++taskIndex) {
            buildOwnerOverlayStrip(taskIndex);
        }
    } else {
        workQueue->runBatch(totalOverlayTasks, buildOwnerOverlayStrip);
    }

    const bool hasBaseOverlay = activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.size() == cellCount;
    populateActiveSurfaceFlowSnapshotTelemetry(activePatch, *snapshot, referenceWetPatch);

    const std::size_t stripCount = (snapshotSide + snapshotParallelRowsPerStrip - 1U) / snapshotParallelRowsPerStrip;
    std::vector<double> stripMinimumElevations(stripCount, std::numeric_limits<double>::max());
    std::vector<double> stripMaximumElevations(stripCount, std::numeric_limits<double>::lowest());

    const auto fillSnapshotStrip = [&](std::size_t stripIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(stripIndex * snapshotParallelRowsPerStrip);
        const std::uint32_t endRow = std::min(snapshotSide, beginRow + snapshotParallelRowsPerStrip);
        double localMinimumElevation = std::numeric_limits<double>::max();
        double localMaximumElevation = std::numeric_limits<double>::lowest();

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
            for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
                const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
                const auto& gatherCell = table.cells[index];
                const std::size_t ownerOffset = ownerOverlayOffsets[gatherCell.ownerSlotIndex];
                SampledCellOverlay sampled{};
                if (gatherCell.validOwnerProjection != 0U && ownerOffset != std::numeric_limits<std::size_t>::max()) {
                    sampled =
                        gatherOverlayFromPrecomputedOwner(table.ownerOverlayScratch.data() + ownerOffset, gatherCell);
                } else if (hasBaseOverlay) {
                    const auto& base = activePatch.neighborhoodBaseOverlay;
                    const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
                    sampled = SampledCellOverlay{
                        .surfaceElevationMeters = base.surfaceElevationMeters[index],
                        .temperatureKelvin = base.temperatureKelvin[index],
                        .bulkTemperatureKelvin = base.temperatureKelvin[index],
                        .liquidMassFraction = base.liquidMassFraction[index],
                        .mobileDepthMeters = base.mobileDepthMeters[index],
                        .accretedBedThicknessMeters = 0.0f,
                        .matteAlbedoRgb = base.matteAlbedoRgb[index],
                    };
                    blendUnvisitedNeighborhoodApronCell(activePatch, *snapshot, localEast, localSouth,
                                                        sampled.surfaceElevationMeters, sampled.temperatureKelvin,
                                                        sampled.mobileDepthMeters, sampled.surfaceElevationMeters,
                                                        sampled.temperatureKelvin);
                    sampled.matteAlbedoRgb = evaluateLocalFlowCellMatteAlbedoRgb(
                        base.matteAlbedoRgb[index], static_cast<double>(base.temperatureKelvin[index]),
                        static_cast<double>(sampled.temperatureKelvin), static_cast<double>(sampled.mobileDepthMeters),
                        0.0);
                } else if (activePatch.hasActiveMobileFlow) {
                    const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
                    const glm::dvec3 direction = glm::normalize(
                        activePatch.centerDirectionUnit + activePatch.eastAxisUnit * (localEast / radiusMeters) +
                        activePatch.southAxisUnit * (localSouth / radiusMeters));
                    double horizontalFraction = 0.0;
                    double verticalFraction = 0.0;
                    if (projectDirectionOntoWorldSurfaceFlowTile(activePatch.tileKey, direction, radiusMeters,
                                                                 horizontalFraction, verticalFraction)) {
                        sampled =
                            sampleOwnerTileBilinear({&activePatch, nullptr}, horizontalFraction, verticalFraction);
                    }
                }
                snapshot->surfaceElevationMeters[index] = sampled.surfaceElevationMeters;
                snapshot->temperatureKelvin[index] = sampled.temperatureKelvin;
                snapshot->bulkTemperatureKelvin[index] = sampled.bulkTemperatureKelvin;
                snapshot->liquidMassFraction[index] = sampled.liquidMassFraction;
                snapshot->mobileDepthMeters[index] = sampled.mobileDepthMeters;
                snapshot->accretedBedThicknessMeters[index] = sampled.accretedBedThicknessMeters;
                snapshot->matteAlbedoRgb[index] = sampled.matteAlbedoRgb;
                localMinimumElevation = std::min(localMinimumElevation, sampled.surfaceElevationMeters);
                localMaximumElevation = std::max(localMaximumElevation, sampled.surfaceElevationMeters);
            }
        }
        stripMinimumElevations[stripIndex] = localMinimumElevation;
        stripMaximumElevations[stripIndex] = localMaximumElevation;
    };

    if (workQueue == nullptr || stripCount <= 1U) {
        for (std::size_t stripIndex = 0U; stripIndex < stripCount; ++stripIndex) {
            fillSnapshotStrip(stripIndex);
        }
    } else {
        workQueue->runBatch(stripCount, fillSnapshotStrip);
    }

    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();
    for (std::size_t stripIndex = 0U; stripIndex < stripCount; ++stripIndex) {
        minimumElevation = std::min(minimumElevation, stripMinimumElevations[stripIndex]);
        maximumElevation = std::max(maximumElevation, stripMaximumElevations[stripIndex]);
    }
    snapshot->minimumElevationMeters = minimumElevation;
    snapshot->maximumElevationMeters = maximumElevation;
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
