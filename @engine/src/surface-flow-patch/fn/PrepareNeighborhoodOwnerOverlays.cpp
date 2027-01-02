#include "surface-flow-patch/fn/PrepareNeighborhoodOwnerOverlays.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledSeamMomentum.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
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

[[nodiscard]] TileFourBorderDischarges resolveOwnerTileBorderDischarges(const PersistentSurfaceFlowStore& store,
                                                                        const WorldSurfaceFlowTileKey& ownerKey,
                                                                        const OwnerTileReadView& view,
                                                                        double planetRadiusMeters,
                                                                        double fallbackCellSpacingMeters) noexcept {
    TileFourBorderDischarges borders{};
    const std::uint32_t ownerSide = view.hotPatch != nullptr
                                        ? view.hotPatch->gridSideCells
                                        : (view.archivedState != nullptr ? view.archivedState->gridSideCells : 0U);
    const double ownerSpacingMeters =
        view.hotPatch != nullptr ? view.hotPatch->cellSpacingMeters : fallbackCellSpacingMeters;
    const std::uint8_t impermeableMask =
        view.hotPatch != nullptr ? view.hotPatch->impermeableBorderMask
                                 : (view.archivedState != nullptr ? view.archivedState->impermeableBorderMask : 0U);
    if (ownerKey.sourceRunIdentity == 0U || ownerSide < 2U || !(planetRadiusMeters > 0.0) ||
        !(ownerSpacingMeters > 0.0)) {
        return borders;
    }
    const double tileStrideMeters = static_cast<double>(ownerSide) * ownerSpacingMeters;
    constexpr std::array<TileBorderSide, 4U> allBorderSides{TileBorderSide::West, TileBorderSide::East,
                                                            TileBorderSide::North, TileBorderSide::South};
    for (const TileBorderSide borderSide : allBorderSides) {
        if ((impermeableMask & tileBorderMaskBit(borderSide)) != 0U) {
            continue;
        }
        const WorldSurfaceFlowTileKey neighborKey =
            resolveCardinalNeighborTileKey(ownerKey, borderSide, planetRadiusMeters, tileStrideMeters);
        if (neighborKey == ownerKey) {
            continue;
        }
        const bool ownerIsFirst = ownerKey < neighborKey;
        const WorldSurfaceFlowSeamKey seamKey{
            .firstTileKey = ownerIsFirst ? ownerKey : neighborKey,
            .secondTileKey = ownerIsFirst ? neighborKey : ownerKey,
        };
        const auto dischargeIterator = store.seamEdgeDischargesSquareMetersPerSecond.find(seamKey);
        if (dischargeIterator == store.seamEdgeDischargesSquareMetersPerSecond.end() ||
            dischargeIterator->second.size() != ownerSide) {
            continue;
        }
        const auto descriptor = resolveSharedTileSeamDescriptor(seamKey.firstTileKey, seamKey.secondTileKey,
                                                                planetRadiusMeters, tileStrideMeters);
        if (!descriptor) {
            continue;
        }
        const TileBorderSide resolvedOwnerSide =
            ownerIsFirst ? descriptor->firstTileBorderSide : descriptor->secondTileBorderSide;
        if (resolvedOwnerSide != borderSide) {
            continue;
        }
        const TileBorderDischargeView borderView{
            .discharges = dischargeIterator->second.data(),
            .edgeCount = ownerSide,
            .axisSign = tileBorderSeamAxisAlignmentSign(resolvedOwnerSide, ownerIsFirst),
            .reverseSlotOrder = ownerIsFirst ? false : descriptor->reverseSecondTileSlotOrder,
        };
        (borderSide == TileBorderSide::West    ? borders.west
         : borderSide == TileBorderSide::East  ? borders.east
         : borderSide == TileBorderSide::North ? borders.north
                                               : borders.south) = borderView;
    }
    return borders;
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
    table.ownerOverlayOffsetsScratch.assign(ownerSlotCount, std::numeric_limits<std::size_t>::max());
    prepared.ownerOverlayOffsets = table.ownerOverlayOffsetsScratch;
    prepared.referenceWetPatch = activePatch.hasActiveMobileFlow ? &activePatch : nullptr;
    prepared.resolvedFluidKind = activePatch.fluidKind;

    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto ownerViews = frameArena::makeFilledArenaVector<OwnerTileReadView>(scratchArena, ownerSlotCount);
    auto ownerVelocityRotations =
        frameArena::makeFilledArenaVector<OwnerTangentVelocityProjectionMatrix>(scratchArena, ownerSlotCount);
    auto ownerBorderDischarges =
        frameArena::makeFilledArenaVector<TileFourBorderDischarges>(scratchArena, ownerSlotCount);
    auto presentOwnerSlots = frameArena::makeArenaVector<std::size_t>(scratchArena, ownerSlotCount);

    for (std::size_t slot = 0U; slot < ownerSlotCount; ++slot) {
        ownerViews[slot] = resolveSynchronizedOwnerTile(store, activePatch, table.ownerTileKeys[slot]);
        if (ownerViews[slot].hotPatch == nullptr && ownerViews[slot].archivedState == nullptr) {
            continue;
        }
        table.ownerOverlayOffsetsScratch[slot] = presentOwnerSlots.size() * cellsPerTile;
        ownerVelocityRotations[slot] = resolveOwnerVelocityRotationIntoTarget(
            ownerViews[slot], table.ownerTileKeys[slot], activePatch.planetRadiusMeters, activePatch);
        ownerBorderDischarges[slot] =
            resolveOwnerTileBorderDischarges(store, table.ownerTileKeys[slot], ownerViews[slot],
                                             activePatch.planetRadiusMeters, activePatch.cellSpacingMeters);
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
            const SampledCellOverlay overlay =
                readOwnerCellOverlay(view, cellIndex, fallbackGravityMetersPerSecondSquared,
                                     activePatch.cellSpacingMeters, &ownerBorderDischarges[slot]);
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
