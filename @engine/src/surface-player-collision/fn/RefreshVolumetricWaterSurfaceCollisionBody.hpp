#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/BuildVolumetricWaterSurfaceCollisionShape.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/fn/InternalVolumetricWaterCollisionSignatures.hpp"
#include "surface-player-collision/schema/VolumetricWaterSurfaceCollisionState.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {
namespace detail {

[[nodiscard]] inline bool destroyVolumetricWaterSurfaceBodyIfPresent(JPH::PhysicsSystem& world,
                                                                     JPH::BodyID& waterSurfaceBody) noexcept {
    if (waterSurfaceBody.IsInvalid()) {
        return false;
    }
    auto& bodyInterface = world.GetBodyInterface();
    bodyInterface.RemoveBody(waterSurfaceBody);
    bodyInterface.DestroyBody(waterSurfaceBody);
    waterSurfaceBody = JPH::BodyID{};
    return true;
}

} // namespace detail

inline void deactivateVolumetricWaterSurfaceCollisionBody(VolumetricWaterSurfaceCollisionState& state,
                                                          JPH::PhysicsSystem& world,
                                                          JPH::BodyID& waterSurfaceBody) noexcept {
    static_cast<void>(detail::destroyVolumetricWaterSurfaceBodyIfPresent(world, waterSurfaceBody));
    state.active = false;
    state.valid = false;
}

// Companion static Jolt surface body for open liquid water (excluding consolidated sea ice) paired with the 3D
// volumetric solid rock body so coastal cliffs and overhangs stay solid right up to and over water while open water
// support remains consistent with the 2.5D collision patch and surface queries.
[[nodiscard]] inline bool refreshVolumetricWaterSurfaceCollisionBody(
    VolumetricWaterSurfaceCollisionState& state, JPH::PhysicsSystem& world, JPH::BodyID& waterSurfaceBody,
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec3 feetMeters) {
    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) && !relief.localFlow->ambientOnly)
            ? relief.localFlow.get()
            : nullptr;
    const bool activeWaterFlow = activeFlow != nullptr && activeFlow->fluidKind == SurfaceFlowFluidKind::Water;
    if (!planetary.hasAuthoritativeSurfaceWater && !activeWaterFlow) {
        const bool removedBody = detail::destroyVolumetricWaterSurfaceBodyIfPresent(world, waterSurfaceBody);
        state.active = false;
        state.valid = false;
        return removedBody;
    }

    constexpr std::int32_t brickEdgeSigned =
        static_cast<std::int32_t>(surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
    constexpr double brickEdgeMeters = static_cast<double>(brickEdgeSigned);
    constexpr std::int32_t patchWidthBricks = 2 * volumetricWaterSurfaceHorizontalReachBricks + 1;
    const glm::ivec2 centerBrickHorizontal{
        static_cast<std::int32_t>(std::floor(feetMeters.x / brickEdgeMeters)),
        static_cast<std::int32_t>(std::floor(feetMeters.z / brickEdgeMeters)),
    };
    const double originEastMeters =
        static_cast<double>((centerBrickHorizontal.x - volumetricWaterSurfaceHorizontalReachBricks) * brickEdgeSigned);
    const double originSouthMeters =
        static_cast<double>((centerBrickHorizontal.y - volumetricWaterSurfaceHorizontalReachBricks) * brickEdgeSigned);
    const double patchExtentMeters = static_cast<double>(patchWidthBricks * brickEdgeSigned);
    const glm::dvec2 patchMinimumMeters{originEastMeters, originSouthMeters};
    const glm::dvec2 patchMaximumMeters{originEastMeters + patchExtentMeters, originSouthMeters + patchExtentMeters};
    const bool activeNonWaterFlowOverlapsPatch =
        activeFlow != nullptr && activeFlow->fluidKind != SurfaceFlowFluidKind::Water &&
        chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters, patchMinimumMeters, patchMaximumMeters);
    const std::uint64_t observedMagmaOccupancySignature =
        activeNonWaterFlowOverlapsPatch
            ? detail::computeLocalMagmaOccupancyCollisionSignature(*activeFlow, explorer, radiusMeters,
                                                                   patchMinimumMeters, patchMaximumMeters)
            : 0U;
    const bool activeWaterFlowAffectsPatch =
        activeWaterFlow &&
        doesLocalSurfaceFlowAffectSolidCollision(explorer, &relief, activeFlow, radiusMeters, feetMeters);
    const bool localFlowAffectsSolidCollision = activeWaterFlowAffectsPatch || observedMagmaOccupancySignature != 0U;
    const std::uint64_t observedLocalFlowRevision =
        activeWaterFlowAffectsPatch ? std::max<std::uint64_t>(activeFlow->patchRevision, 1U) : 0U;
    const std::uint64_t observedLocalFlowAnchorSignature =
        activeWaterFlowAffectsPatch ? detail::computeLocalFlowWaterCollisionSignature(*activeFlow)
                                    : observedMagmaOccupancySignature;
    const surfaceBolides::LiveBolideCraterLedger* activeBolideLedger =
        (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()))
            ? relief.liveBolideCraters.get()
            : nullptr;
    const seismicMechanics::LiveSeismicLedger* activeSeismicLedger =
        (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()))
            ? relief.liveSeismicEdits.get()
            : nullptr;
    const std::uint64_t observedBolideLedgerRevision =
        activeBolideLedger != nullptr ? std::max<std::uint64_t>(activeBolideLedger->ledgerRevision, 1U) : 0U;
    const std::uint64_t observedSeismicLedgerRevision =
        activeSeismicLedger != nullptr ? std::max<std::uint64_t>(activeSeismicLedger->ledgerRevision, 1U) : 0U;
    const bool patchTouchesLiveBolideEdits =
        activeBolideLedger != nullptr &&
        surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeBolideLedger, explorer, radiusMeters,
                                                            patchMinimumMeters, patchMaximumMeters);
    const bool patchTouchesLiveSeismicEdits =
        activeSeismicLedger != nullptr &&
        seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*activeSeismicLedger, explorer, radiusMeters,
                                                             patchMinimumMeters, patchMaximumMeters);
    const std::uint64_t observedBolideGeometrySignature =
        patchTouchesLiveBolideEdits ? detail::computeLiveBolideLedgerGeometrySignature(*activeBolideLedger) : 0U;
    const std::uint64_t observedSeismicGeometrySignature =
        patchTouchesLiveSeismicEdits ? detail::computeLiveSeismicLedgerGeometrySignature(*activeSeismicLedger) : 0U;
    const bool sameFrameAndBase = state.valid && state.planetaryCells == &planetary &&
                                  state.baseRevision == relief.baseRevision && state.chartUp == explorer.up &&
                                  state.chartEast == explorer.east && state.chartRadiusMeters == radiusMeters;
    const bool flowStateUnchanged =
        (localFlowAffectsSolidCollision == state.localFlowAffectsSolidCollision) &&
        (!localFlowAffectsSolidCollision || (observedLocalFlowRevision == state.localFlowRevision &&
                                             observedLocalFlowAnchorSignature == state.localFlowAnchorSignature));
    const bool bolideStateUnchanged = (!state.patchTouchedLiveBolideEdits && !patchTouchesLiveBolideEdits) ||
                                      (observedBolideLedgerRevision == state.liveBolideLedgerRevision &&
                                       patchTouchesLiveBolideEdits == state.patchTouchedLiveBolideEdits &&
                                       observedBolideGeometrySignature == state.liveBolideGeometrySignature);
    const bool seismicStateUnchanged = (!state.patchTouchedLiveSeismicEdits && !patchTouchesLiveSeismicEdits) ||
                                       (observedSeismicLedgerRevision == state.liveSeismicLedgerRevision &&
                                        patchTouchesLiveSeismicEdits == state.patchTouchedLiveSeismicEdits &&
                                        observedSeismicGeometrySignature == state.liveSeismicGeometrySignature);
    if (sameFrameAndBase && state.centerBrickHorizontalCoordinates == centerBrickHorizontal && flowStateUnchanged &&
        bolideStateUnchanged && seismicStateUnchanged) {
        state.liveBolideLedgerRevision = observedBolideLedgerRevision;
        state.liveSeismicLedgerRevision = observedSeismicLedgerRevision;
        state.liveBolideGeometrySignature = observedBolideGeometrySignature;
        state.liveSeismicGeometrySignature = observedSeismicGeometrySignature;
        state.patchTouchedLiveBolideEdits = patchTouchesLiveBolideEdits;
        state.patchTouchedLiveSeismicEdits = patchTouchesLiveSeismicEdits;
        return false;
    }

    const JPH::RefConst<JPH::Shape> waterShape = buildVolumetricWaterSurfaceCollisionShape(
        explorer, relief, localFlowAffectsSolidCollision ? activeFlow : nullptr, localFlowAffectsSolidCollision,
        radiusMeters, originEastMeters, originSouthMeters);

    JPH::BodyID nextBody{};
    if (waterShape) {
        const JPH::BodyCreationSettings bodySettings(waterShape, JPH::RVec3{originEastMeters, 0.0, originSouthMeters},
                                                     JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        nextBody = world.GetBodyInterface().CreateAndAddBody(bodySettings, JPH::EActivation::DontActivate);
        if (nextBody.IsInvalid()) {
            throw std::runtime_error("Jolt volumetric water surface collision body capacity exhausted");
        }
    }

    const bool removedOldBody = detail::destroyVolumetricWaterSurfaceBodyIfPresent(world, waterSurfaceBody);
    waterSurfaceBody = nextBody;
    state.centerBrickHorizontalCoordinates = centerBrickHorizontal;
    state.planetaryCells = &planetary;
    state.baseRevision = relief.baseRevision;
    state.localFlowRevision = observedLocalFlowRevision;
    state.localFlowAnchorSignature = observedLocalFlowAnchorSignature;
    state.liveBolideLedgerRevision = observedBolideLedgerRevision;
    state.liveSeismicLedgerRevision = observedSeismicLedgerRevision;
    state.liveBolideGeometrySignature = observedBolideGeometrySignature;
    state.liveSeismicGeometrySignature = observedSeismicGeometrySignature;
    state.localFlowAffectsSolidCollision = localFlowAffectsSolidCollision;
    state.patchTouchedLiveBolideEdits = patchTouchesLiveBolideEdits;
    state.patchTouchedLiveSeismicEdits = patchTouchesLiveSeismicEdits;
    state.chartUp = explorer.up;
    state.chartEast = explorer.east;
    state.chartRadiusMeters = radiusMeters;
    state.active = !waterSurfaceBody.IsInvalid();
    state.valid = true;
    return removedOldBody || !waterSurfaceBody.IsInvalid();
}

} // namespace derivean::engine::surfaceExplorer
