#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

struct LocalSignedDistanceCollisionBodyState {
    std::shared_ptr<const LocalSignedDistanceCollisionField> activeField;
    JPH::ShapeRefC cachedShape;
    glm::dvec3 cachedOriginChartMeters{0.0, 0.0, 0.0};
    std::uint64_t cachedFieldRevision = 0U;
    bool active = false;
};

[[nodiscard]] inline bool canUseLocalSignedDistanceCollisionField(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief,
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& field, double radiusMeters,
    glm::dvec3 feetMeters) noexcept {
    if (explorer.flying || !field || !field->isReady()) {
        return false;
    }
    const auto [expectedSourceMatterRevision, expectedCollisionOverlayRevision] =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, relief, radiusMeters, feetMeters);
    if (!field->matchesContext(explorer.up, explorer.east, radiusMeters, expectedSourceMatterRevision,
                               expectedCollisionOverlayRevision)) {
        return false;
    }
    const glm::dvec3 headMeters = feetMeters + glm::dvec3{0.0, static_cast<double>(surfacePlayerClearanceMeters), 0.0};
    return field->containsChartPoint(feetMeters, 1.5) && field->containsChartPoint(headMeters, 1.0);
}

inline void deactivateLocalSignedDistanceCollisionBody(LocalSignedDistanceCollisionBodyState& state,
                                                       JPH::PhysicsSystem& world, JPH::BodyID& terrainBody,
                                                       bool& invalidated) noexcept {
    if (!state.active) {
        state.activeField.reset();
        state.cachedShape = nullptr;
        state.cachedFieldRevision = 0U;
        return;
    }
    if (!terrainBody.IsInvalid()) {
        auto& bodyInterface = world.GetBodyInterface();
        bodyInterface.RemoveBody(terrainBody);
        bodyInterface.DestroyBody(terrainBody);
        terrainBody = JPH::BodyID{};
    }
    state.activeField.reset();
    state.cachedShape = nullptr;
    state.cachedFieldRevision = 0U;
    state.active = false;
    invalidated = true;
}

// Returns true when a valid static Jolt mesh body backs `field` (either already resident or newly extracted).
// Returns false when `field` contains zero extracted triangles (all-solid or all-air bubble) so the caller cleanly
// falls back to the authoritative 2.5D collider instead of leaving the player without floor support.
[[nodiscard]] inline bool refreshLocalSignedDistanceCollisionBody(
    LocalSignedDistanceCollisionBodyState& state, JPH::PhysicsSystem& world, JPH::BodyID& terrainBody,
    bool& invalidated, const std::shared_ptr<const LocalSignedDistanceCollisionField>& field, bool& rebuiltOut) {
    rebuiltOut = false;
    if (!field || !field->isReady()) {
        return false;
    }
    const bool alreadyResident = state.active && !invalidated && state.activeField == field &&
                                 state.cachedFieldRevision == field->fieldRevision &&
                                 state.cachedOriginChartMeters == field->originChartMeters && !terrainBody.IsInvalid();
    if (alreadyResident) {
        return true;
    }

    const ExtractedCollisionShapeSummary extracted = buildSurfaceNetsCollisionShape(*field);
    if (!extracted.shape) {
        deactivateLocalSignedDistanceCollisionBody(state, world, terrainBody, invalidated);
        return false;
    }
    const JPH::BodyCreationSettings settings(
        extracted.shape, JPH::RVec3{field->originChartMeters.x, field->originChartMeters.y, field->originChartMeters.z},
        JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
    const JPH::BodyID nextBody = world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
    if (nextBody.IsInvalid()) {
        throw std::runtime_error("Jolt local signed-distance collision body capacity exhausted");
    }

    if (!terrainBody.IsInvalid()) {
        auto& bodyInterface = world.GetBodyInterface();
        bodyInterface.RemoveBody(terrainBody);
        bodyInterface.DestroyBody(terrainBody);
    }
    terrainBody = nextBody;
    state.activeField = field;
    state.cachedShape = extracted.shape;
    state.cachedOriginChartMeters = field->originChartMeters;
    state.cachedFieldRevision = field->fieldRevision;
    state.active = true;
    invalidated = false;
    rebuiltOut = true;
    return true;
}

} // namespace derivean::engine::surfaceExplorer
