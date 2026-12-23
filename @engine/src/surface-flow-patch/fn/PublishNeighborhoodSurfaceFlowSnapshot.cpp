#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodSnapshotGatherTable.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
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
    const ArchivedSurfaceFlowTileState* referenceArchivedOwner = nullptr;
    for (std::size_t slot = 0U; slot < ownerSlotCount; ++slot) {
        ownerViews[slot] = resolveSynchronizedOwnerTile(store, activePatch, table.ownerTileKeys[slot]);
        if (ownerViews[slot].hotPatch != nullptr || ownerViews[slot].archivedState != nullptr) {
            ownerOverlayOffsets[slot] = presentOwnerSlots.size() * cellsPerTile;
            presentOwnerSlots.push_back(slot);
            if (referenceWetPatch == nullptr && ownerViews[slot].hotPatch != nullptr) {
                referenceWetPatch = ownerViews[slot].hotPatch;
            }
            if (ownerViews[slot].archivedState != nullptr &&
                (referenceArchivedOwner == nullptr || (!referenceArchivedOwner->oceanWaveForcing.valid &&
                                                       ownerViews[slot].archivedState->oceanWaveForcing.valid))) {
                referenceArchivedOwner = ownerViews[slot].archivedState;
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
                .initialWaterMask = overlay.initialWaterMask,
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

    if (referenceWetPatch != nullptr) {
        snapshot->fluidKind = referenceWetPatch->fluidKind;
    } else if (!presentOwnerSlots.empty() && ownerViews[presentOwnerSlots.front()].archivedState != nullptr) {
        snapshot->fluidKind = ownerViews[presentOwnerSlots.front()].archivedState->fluidKind;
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
                        .initialWaterMask =
                            static_cast<std::uint8_t>(base.mobileDepthMeters[index] > 1.0e-3f ? 1U : 0U),
                    };
                    blendUnvisitedNeighborhoodApronCell(activePatch, *snapshot, localEast, localSouth,
                                                        sampled.surfaceElevationMeters, sampled.temperatureKelvin,
                                                        sampled.mobileDepthMeters, sampled.surfaceElevationMeters,
                                                        sampled.temperatureKelvin);
                    if (snapshot->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
                        sampled.matteAlbedoRgb = evaluateLocalFlowCellMatteAlbedoRgb(
                            base.matteAlbedoRgb[index], static_cast<double>(base.temperatureKelvin[index]),
                            static_cast<double>(sampled.temperatureKelvin),
                            static_cast<double>(sampled.mobileDepthMeters), 0.0);
                    }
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
                snapshot->initialWaterMask[index] = sampled.initialWaterMask;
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
    const PatchOceanWaveForcingState& resolvedOceanWaveForcing =
        referenceWetPatch != nullptr ? referenceWetPatch->oceanWaveForcing
                                     : (referenceArchivedOwner != nullptr ? referenceArchivedOwner->oceanWaveForcing
                                                                          : activePatch.oceanWaveForcing);
    computeSnapshotWaveExposureAndFoam(resolvedOceanWaveForcing, *snapshot);
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
