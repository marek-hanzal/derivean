#pragma once

#include "jolt/schema/JoltBodyHandle.hpp"
#include "jolt/service/JoltBodyPool.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/fn/ResolveLocalSignedDistanceFieldTransform.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

struct LocalSignedDistanceCollisionBodyState {
    std::shared_ptr<const LocalSignedDistanceCollisionField> activeField;
    LocalSignedDistanceFieldChartTransform activeTransform{};
    JPH::ShapeRefC cachedShape;
    glm::dvec3 cachedOriginChartMeters{0.0, 0.0, 0.0};
    double cachedRotationAroundUpRadians = 0.0;
    std::uint64_t cachedFieldRevision = 0U;
    bool hasSurfaceMesh = false;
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
                                                       JPH::PhysicsSystem& world, jolt::JoltBodyPool& bodyPool,
                                                       jolt::JoltBodyHandle& terrainBodyHandle,
                                                       bool& invalidated) noexcept {
    if (!state.active) {
        state.activeField.reset();
        state.activeTransform = {};
        state.cachedShape = nullptr;
        state.cachedFieldRevision = 0U;
        state.hasSurfaceMesh = false;
        return;
    }
    if (bodyPool.destroyBody(world, terrainBodyHandle)) {
        terrainBodyHandle = jolt::JoltBodyHandle{};
    }
    state.activeField.reset();
    state.activeTransform = {};
    state.cachedShape = nullptr;
    state.cachedOriginChartMeters = {0.0, 0.0, 0.0};
    state.cachedRotationAroundUpRadians = 0.0;
    state.cachedFieldRevision = 0U;
    state.hasSurfaceMesh = false;
    state.active = false;
    invalidated = true;
}

// Returns true when volumetric 3D SDF collision owns this step (either via an active static Jolt Surface Nets mesh
// or an authoritative live-GPU zero-crossing-free all-air/all-solid bubble). Returns false in headless/non-GPU mode
// when zero triangles were extracted so headless CPU checks retain 2.5D relief support.
[[nodiscard]] inline bool refreshLocalSignedDistanceCollisionBody(
    LocalSignedDistanceCollisionBodyState& state, JPH::PhysicsSystem& world, jolt::JoltBodyPool& bodyPool,
    jolt::JoltBodyHandle& terrainBodyHandle, bool& invalidated,
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& field,
    const LocalSignedDistanceFieldChartTransform& chartTransform, bool preserveVolumetricOwnershipWhenEmpty,
    bool& rebuiltOut, const ExtractedCollisionShapeSummary* prebuiltShape = nullptr) {
    rebuiltOut = false;
    if (!field || !field->isReady() || !chartTransform.valid) {
        return false;
    }
    const bool hasLiveTerrainBody = bodyPool.contains(terrainBodyHandle);
    const bool sameFieldResident =
        state.active && !invalidated && state.activeField == field && state.cachedFieldRevision == field->fieldRevision;
    const bool samePose =
        state.cachedOriginChartMeters == chartTransform.bodyOriginChartMeters &&
        std::abs(state.cachedRotationAroundUpRadians - chartTransform.bodyRotationAroundUpRadians) <= 1.0e-12;
    if (sameFieldResident && samePose && (!state.hasSurfaceMesh || hasLiveTerrainBody)) {
        state.activeTransform = chartTransform;
        return true;
    }
    if (sameFieldResident && state.hasSurfaceMesh && state.cachedShape != nullptr && hasLiveTerrainBody) {
        const JPH::RVec3 nextPosition{chartTransform.bodyOriginChartMeters.x, chartTransform.bodyOriginChartMeters.y,
                                      chartTransform.bodyOriginChartMeters.z};
        const JPH::Quat nextRotation =
            chartTransform.isIdentity
                ? JPH::Quat::sIdentity()
                : JPH::Quat::sRotation(JPH::Vec3::sAxisY(),
                                       static_cast<float>(chartTransform.bodyRotationAroundUpRadians));
        static_cast<void>(bodyPool.setPositionAndRotation(world, terrainBodyHandle, nextPosition, nextRotation,
                                                          JPH::EActivation::DontActivate));
        state.activeTransform = chartTransform;
        state.cachedOriginChartMeters = chartTransform.bodyOriginChartMeters;
        state.cachedRotationAroundUpRadians = chartTransform.bodyRotationAroundUpRadians;
        return true;
    }

    ExtractedCollisionShapeSummary fallbackExtracted{};
    if (prebuiltShape == nullptr) {
        fallbackExtracted = buildSurfaceNetsCollisionShape(*field);
    }
    const ExtractedCollisionShapeSummary& extracted = prebuiltShape != nullptr ? *prebuiltShape : fallbackExtracted;
    if (!extracted.shape) {
        if (!preserveVolumetricOwnershipWhenEmpty) {
            deactivateLocalSignedDistanceCollisionBody(state, world, bodyPool, terrainBodyHandle, invalidated);
            return false;
        }
        if (bodyPool.destroyBody(world, terrainBodyHandle)) {
            terrainBodyHandle = jolt::JoltBodyHandle{};
        }
        state.activeField = field;
        state.activeTransform = chartTransform;
        state.cachedShape = nullptr;
        state.cachedOriginChartMeters = chartTransform.bodyOriginChartMeters;
        state.cachedRotationAroundUpRadians = chartTransform.bodyRotationAroundUpRadians;
        state.cachedFieldRevision = field->fieldRevision;
        state.hasSurfaceMesh = false;
        state.active = true;
        invalidated = false;
        return true;
    }

    const JPH::Quat bodyRotation =
        chartTransform.isIdentity
            ? JPH::Quat::sIdentity()
            : JPH::Quat::sRotation(JPH::Vec3::sAxisY(), static_cast<float>(chartTransform.bodyRotationAroundUpRadians));
    const JPH::BodyCreationSettings settings(extracted.shape,
                                             JPH::RVec3{chartTransform.bodyOriginChartMeters.x,
                                                        chartTransform.bodyOriginChartMeters.y,
                                                        chartTransform.bodyOriginChartMeters.z},
                                             bodyRotation, JPH::EMotionType::Static, 0);
    const jolt::JoltBodyHandle nextBodyHandle =
        bodyPool.createAndAddBody(world, settings, JPH::EActivation::DontActivate);
    if (!nextBodyHandle.isValid()) {
        throw std::runtime_error("Jolt local signed-distance collision body capacity exhausted");
    }
    static_cast<void>(bodyPool.destroyBody(world, terrainBodyHandle));
    terrainBodyHandle = nextBodyHandle;
    state.activeField = field;
    state.activeTransform = chartTransform;
    state.cachedShape = extracted.shape;
    state.cachedOriginChartMeters = chartTransform.bodyOriginChartMeters;
    state.cachedRotationAroundUpRadians = chartTransform.bodyRotationAroundUpRadians;
    state.cachedFieldRevision = field->fieldRevision;
    state.hasSurfaceMesh = true;
    state.active = true;
    invalidated = false;
    rebuiltOut = true;
    return true;
}

} // namespace derivean::engine::surfaceExplorer
