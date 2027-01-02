#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodSnapshotGatherTable.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/PrepareNeighborhoodOwnerOverlays.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::uint32_t snapshotParallelRowsPerStrip = 8U;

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
    const PreparedNeighborhoodOwnerOverlays preparedOwners =
        prepareNeighborhoodOwnerOverlays(store, activePatch, workQueue);
    if (!preparedOwners.hasAnyPresentOwner) {
        activePatch.snapshot.reset();
        return nullptr;
    }

    snapshot->fluidKind = preparedOwners.resolvedFluidKind;
    const bool isWaterSnapshot = snapshot->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
    const bool exportPersistentBreakingFoam = isWaterSnapshot && preparedOwners.anyOwnerHasPersistentBreakingFoam;
    snapshot->initializedWithAmbientOceanWaves = isWaterSnapshot && preparedOwners.anyOwnerInitializedWithAmbientWaves;
    if (isWaterSnapshot) {
        snapshot->surfaceVelocityEastMetersPerSecond.resize(cellCount);
        snapshot->surfaceVelocitySouthMetersPerSecond.resize(cellCount);
        if (exportPersistentBreakingFoam) {
            snapshot->breakingFoamFraction.resize(cellCount);
        }
    } else {
        snapshot->surfaceVelocityEastMetersPerSecond.clear();
        snapshot->surfaceVelocitySouthMetersPerSecond.clear();
        snapshot->breakingFoamFraction.clear();
    }

    const bool hasBaseOverlay = activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.size() == cellCount;
    populateActiveSurfaceFlowSnapshotTelemetry(activePatch, *snapshot, preparedOwners.referenceWetPatch);

    const auto& table = activePatch.neighborhoodGatherTable;
    const std::size_t stripCount = (snapshotSide + snapshotParallelRowsPerStrip - 1U) / snapshotParallelRowsPerStrip;
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto stripMinimumElevations =
        frameArena::makeFilledArenaVector<double>(scratchArena, stripCount, std::numeric_limits<double>::max());
    auto stripMaximumElevations =
        frameArena::makeFilledArenaVector<double>(scratchArena, stripCount, std::numeric_limits<double>::lowest());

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
                const std::size_t ownerOffset = preparedOwners.ownerOverlayOffsets[gatherCell.ownerSlotIndex];
                SampledCellOverlay sampled{};
                if (gatherCell.validOwnerProjection != 0U && ownerOffset != std::numeric_limits<std::size_t>::max()) {
                    sampled = gatherOverlayFromPrecomputedOwner(table.ownerOverlayScratch.data() + ownerOffset,
                                                                gatherCell, isWaterSnapshot);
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
                    if (!isWaterSnapshot) {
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
                        sampled = sampleOwnerTileBilinear({&activePatch, nullptr}, horizontalFraction, verticalFraction,
                                                          isWaterSnapshot);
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
                if (isWaterSnapshot) {
                    snapshot->surfaceVelocityEastMetersPerSecond[index] = sampled.surfaceVelocityEastMetersPerSecond;
                    snapshot->surfaceVelocitySouthMetersPerSecond[index] = sampled.surfaceVelocitySouthMetersPerSecond;
                    if (exportPersistentBreakingFoam) {
                        snapshot->breakingFoamFraction[index] = sampled.breakingFoamFraction;
                    }
                }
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
        preparedOwners.referenceWetPatch != nullptr ? preparedOwners.referenceWetPatch->oceanWaveForcing
                                                    : (preparedOwners.referenceArchivedOwner != nullptr
                                                           ? preparedOwners.referenceArchivedOwner->oceanWaveForcing
                                                           : activePatch.oceanWaveForcing);
    computeSnapshotWaveExposureAndFoam(resolvedOceanWaveForcing, *snapshot, exportPersistentBreakingFoam);
    activePatch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch
