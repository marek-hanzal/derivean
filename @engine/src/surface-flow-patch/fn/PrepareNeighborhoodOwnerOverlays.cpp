#include "surface-flow-patch/fn/PrepareNeighborhoodOwnerOverlays.hpp"

#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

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

PreparedNeighborhoodOwnerOverlays prepareNeighborhoodOwnerOverlays(const PersistentSurfaceFlowStore& store,
                                                                   LocalSurfaceFlowPatch& activePatch,
                                                                   core::WorkQueue* workQueue) {
    auto& table = activePatch.neighborhoodGatherTable;
    const std::size_t ownerSlotCount = table.ownerTileKeys.size();
    const std::size_t cellsPerTile =
        static_cast<std::size_t>(activePatch.gridSideCells) * static_cast<std::size_t>(activePatch.gridSideCells);

    PreparedNeighborhoodOwnerOverlays prepared{};
    prepared.ownerOverlayOffsets.assign(ownerSlotCount, std::numeric_limits<std::size_t>::max());
    prepared.referenceWetPatch = activePatch.hasActiveMobileFlow ? &activePatch : nullptr;
    prepared.resolvedFluidKind = activePatch.fluidKind;

    std::vector<OwnerTileReadView> ownerViews(ownerSlotCount);
    std::vector<OwnerTangentVelocityProjectionMatrix> ownerVelocityRotations(ownerSlotCount);
    std::vector<std::size_t> presentOwnerSlots;
    presentOwnerSlots.reserve(ownerSlotCount);

    for (std::size_t slot = 0U; slot < ownerSlotCount; ++slot) {
        ownerViews[slot] = resolveSynchronizedOwnerTile(store, activePatch, table.ownerTileKeys[slot]);
        if (ownerViews[slot].hotPatch == nullptr && ownerViews[slot].archivedState == nullptr) {
            continue;
        }
        prepared.ownerOverlayOffsets[slot] = presentOwnerSlots.size() * cellsPerTile;
        ownerVelocityRotations[slot] = resolveOwnerVelocityRotationIntoTarget(
            ownerViews[slot], table.ownerTileKeys[slot], activePatch.planetRadiusMeters, activePatch);
        presentOwnerSlots.push_back(slot);
        prepared.anyOwnerHasPersistentBreakingFoam =
            prepared.anyOwnerHasPersistentBreakingFoam || ownerViewHasPersistentBreakingFoam(ownerViews[slot]);
        if (ownerViews[slot].hotPatch != nullptr) {
            prepared.anyOwnerInitializedWithAmbientWaves = prepared.anyOwnerInitializedWithAmbientWaves ||
                                                           ownerViews[slot].hotPatch->initializedWithAmbientOceanWaves;
            if (prepared.referenceWetPatch == nullptr) {
                prepared.referenceWetPatch = ownerViews[slot].hotPatch;
            }
        }
        if (ownerViews[slot].archivedState != nullptr) {
            prepared.anyOwnerInitializedWithAmbientWaves =
                prepared.anyOwnerInitializedWithAmbientWaves ||
                ownerViews[slot].archivedState->initializedWithAmbientOceanWaves;
            if (prepared.referenceArchivedOwner == nullptr ||
                (!prepared.referenceArchivedOwner->oceanWaveForcing.valid &&
                 ownerViews[slot].archivedState->oceanWaveForcing.valid)) {
                prepared.referenceArchivedOwner = ownerViews[slot].archivedState;
            }
        }
    }
    if (presentOwnerSlots.empty()) {
        return prepared;
    }

    prepared.hasAnyPresentOwner = true;
    if (prepared.referenceWetPatch != nullptr) {
        prepared.resolvedFluidKind = prepared.referenceWetPatch->fluidKind;
    } else if (ownerViews[presentOwnerSlots.front()].archivedState != nullptr) {
        prepared.resolvedFluidKind = ownerViews[presentOwnerSlots.front()].archivedState->fluidKind;
    }

    const double fallbackGravityMetersPerSecondSquared =
        (prepared.referenceWetPatch != nullptr &&
         prepared.referenceWetPatch->surfaceGravityMetersPerSecondSquared > 0.0)
            ? prepared.referenceWetPatch->surfaceGravityMetersPerSecondSquared
            : (activePatch.surfaceGravityMetersPerSecondSquared > 0.0 ? activePatch.surfaceGravityMetersPerSecondSquared
                                                                      : 9.80665);
    table.ownerOverlayScratch.resize(presentOwnerSlots.size() * cellsPerTile);
    constexpr std::size_t overlayStripsPerOwner = 4U;
    const std::size_t totalOverlayTasks = presentOwnerSlots.size() * overlayStripsPerOwner;
    const auto buildOwnerOverlayStrip = [&](std::size_t taskIndex) noexcept {
        const std::size_t presentIndex = taskIndex / overlayStripsPerOwner;
        const std::size_t stripIndex = taskIndex % overlayStripsPerOwner;
        const std::size_t slot = presentOwnerSlots[presentIndex];
        const OwnerTileReadView& view = ownerViews[slot];
        const OwnerTangentVelocityProjectionMatrix& velocityRotation = ownerVelocityRotations[slot];
        const std::size_t beginCell = (stripIndex * cellsPerTile) / overlayStripsPerOwner;
        const std::size_t endCell = ((stripIndex + 1U) * cellsPerTile) / overlayStripsPerOwner;
        PrecomputedOwnerOverlayCell* destination =
            table.ownerOverlayScratch.data() + prepared.ownerOverlayOffsets[slot];
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const SampledCellOverlay overlay = readOwnerCellOverlay(
                view, cellIndex, fallbackGravityMetersPerSecondSquared, activePatch.cellSpacingMeters);
            float rotatedVelocityEast = 0.0f;
            float rotatedVelocitySouth = 0.0f;
            projectOwnerVelocityIntoTargetFrame(velocityRotation, overlay.surfaceVelocityEastMetersPerSecond,
                                                overlay.surfaceVelocitySouthMetersPerSecond, rotatedVelocityEast,
                                                rotatedVelocitySouth);
            destination[cellIndex] = PrecomputedOwnerOverlayCell{
                .surfaceElevationMeters = overlay.surfaceElevationMeters,
                .temperatureKelvin = overlay.temperatureKelvin,
                .bulkTemperatureKelvin = overlay.bulkTemperatureKelvin,
                .liquidMassFraction = overlay.liquidMassFraction,
                .mobileDepthMeters = overlay.mobileDepthMeters,
                .accretedBedThicknessMeters = overlay.accretedBedThicknessMeters,
                .breakingFoamFraction = overlay.breakingFoamFraction,
                .surfaceVelocityEastMetersPerSecond = rotatedVelocityEast,
                .surfaceVelocitySouthMetersPerSecond = rotatedVelocitySouth,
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
    return prepared;
}

} // namespace derivean::engine::surfaceFlowPatch
