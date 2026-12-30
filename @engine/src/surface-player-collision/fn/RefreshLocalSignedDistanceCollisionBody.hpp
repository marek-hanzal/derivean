#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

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
    const SurfaceExplorer& explorer, const std::shared_ptr<const LocalSignedDistanceCollisionField>& field,
    double radiusMeters, glm::dvec3 feetMeters) noexcept {
    if (explorer.flying || !field || !field->isReady()) {
        return false;
    }
    if (field->planetRadiusMeters > 0.0 && std::abs(field->planetRadiusMeters - radiusMeters) > 1.0) {
        return false;
    }
    if (glm::dot(field->chartUp, explorer.up) < 1.0 - 1.0e-12 ||
        glm::dot(field->chartEast, explorer.east) < 1.0 - 1.0e-12) {
        return false;
    }
    return field->containsChartPoint(feetMeters, 1.5);
}

[[nodiscard]] inline bool refreshLocalSignedDistanceCollisionBody(
    LocalSignedDistanceCollisionBodyState& state, JPH::PhysicsSystem& world, JPH::BodyID& terrainBody,
    bool& invalidated, const std::shared_ptr<const LocalSignedDistanceCollisionField>& field) {
    if (!field || !field->isReady()) {
        return false;
    }
    const bool alreadyResident = state.active && !invalidated && state.activeField == field &&
                                 state.cachedFieldRevision == field->fieldRevision &&
                                 state.cachedOriginChartMeters == field->originChartMeters && !terrainBody.IsInvalid();
    if (alreadyResident) {
        return false;
    }

    const ExtractedCollisionShapeSummary extracted = buildSurfaceNetsCollisionShape(*field);
    JPH::BodyID nextBody{};
    if (extracted.shape) {
        const JPH::BodyCreationSettings settings(
            extracted.shape,
            JPH::RVec3{field->originChartMeters.x, field->originChartMeters.y, field->originChartMeters.z},
            JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        nextBody = world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
        if (nextBody.IsInvalid()) {
            throw std::runtime_error("Jolt local signed-distance collision body capacity exhausted");
        }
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
    return true;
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

} // namespace derivean::engine::surfaceExplorer
