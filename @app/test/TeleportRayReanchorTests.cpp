#include "TeleportRayReanchorTests.hpp"

#include "camera/type/CameraRay.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "math/type/Vector3Double.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>

namespace derivean::application::test {

namespace {

using simulation::math::Vector3Double;

Vector3Double planetFrameCoordinates(const engine::voxel::SurfaceAnchor& anchor, const glm::dvec3& local) {
    using namespace simulation::math;
    return addVectors(
        scaleVector(anchor.upAxis, local.y),
        addVectors(scaleVector(anchor.eastAxis, local.x), scaleVector(anchor.northAxis, -local.z))
    );
}

std::optional<Vector3Double> intersectReferenceSphere(
    const Vector3Double& origin, const Vector3Double& unitDirection, double radiusMeters
) {
    using namespace simulation::math;
    const double closestDistanceMeters = -computeDotProduct(origin, unitDirection);
    const double squaredHalfChord = radiusMeters * radiusMeters -
        computeVectorLengthSquared(addVectors(origin, scaleVector(unitDirection, closestDistanceMeters)));
    if (squaredHalfChord < 0.0) {
        return std::nullopt;
    }
    const double hitDistanceMeters = closestDistanceMeters - std::sqrt(squaredHalfChord);
    if (hitDistanceMeters < 0.0) {
        return std::nullopt;
    }
    return addVectors(origin, scaleVector(unitDirection, hitDistanceMeters));
}

bool verifyQueuedTeleportAfterMovement(bool useLiveFlight) {
    using namespace simulation::math;
    constexpr float viewportAspectRatio = 16.0f / 10.0f;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.surfacePositionMeters = useLiveFlight
        ? glm::vec3{0.0f, 25000.0f, 0.0f}
        : glm::vec3{2.0f, 25000.0f, -1.25f};
    world.cameraState.isWalkModeEnabled = false;
    world.cameraState.surfacePitchRadians = -1.2f;
    world.cameraState.surfaceYawRadians = std::numbers::pi_v<float> / 2.0f;
    world.latestSurfaceProbeResult.hasCrosshairRaySample = false;
    if (engine::player::teleportPlayerToCrosshairTarget(world) || !world.pendingCrosshairTeleport) {
        std::fprintf(stderr, "[test-fast] FAILED (#173 could not queue the Shift+click ray)\n");
        return false;
    }

    const auto previousAnchor = world.surfaceAnchor;
    const auto previousGeneration = world.surfaceAnchorGeneration;
    const auto clickedRay = engine::player::resolveSurfaceProbeRayForFrame(world, viewportAspectRatio);
    auto clickedOriginLocal = glm::dvec3{clickedRay.origin};
    clickedOriginLocal.y += previousAnchor.planetRadiusMeters;
    const auto clickedOrigin = planetFrameCoordinates(previousAnchor, clickedOriginLocal);
    const auto clickedDirection = normalizeVector(planetFrameCoordinates(previousAnchor, glm::dvec3{clickedRay.directionUnit}));

    if (useLiveFlight) {
        engine::player::PlayerLocomotionCommand command{};
        command.rightInput = 1.0f;
        command.boostHeld = true;
        engine::player::stepPlayerLocomotion(world, command, engine::world::kCanonicalMicroStepSeconds);
    } else {
        engine::world::moveSurfaceCameraAndReanchor(world, 1500.0f, -600.0f, 20.0f);
    }
    if (!world.pendingCrosshairTeleport || world.surfaceAnchorGeneration != previousGeneration + 1U ||
        world.pendingTeleportAnchorGeneration != world.surfaceAnchorGeneration) {
        std::fprintf(stderr, "[test-fast] FAILED (#173 queued ray did not follow the new anchor generation)\n");
        return false;
    }

    const auto probeRay = engine::player::resolveSurfaceProbeRayForFrame(world, viewportAspectRatio);
    auto probeOriginLocal = glm::dvec3{probeRay.origin};
    probeOriginLocal.y += world.surfaceAnchor.planetRadiusMeters;
    const auto probeOrigin = planetFrameCoordinates(world.surfaceAnchor, probeOriginLocal);
    const auto probeDirection = normalizeVector(planetFrameCoordinates(world.surfaceAnchor, glm::dvec3{probeRay.directionUnit}));
    const auto clickedHit = intersectReferenceSphere(clickedOrigin, clickedDirection, previousAnchor.planetRadiusMeters);
    const auto probeHit = intersectReferenceSphere(probeOrigin, probeDirection, world.surfaceAnchor.planetRadiusMeters);
    if (!clickedHit || !probeHit) {
        std::fprintf(stderr, "[test-fast] FAILED (#173 queued ray missed the reference sphere)\n");
        return false;
    }

    const double originErrorMeters = computeVectorLength(subtractVectors(probeOrigin, clickedOrigin));
    const double directionError = computeVectorLength(subtractVectors(probeDirection, clickedDirection));
    const double hitErrorMeters = computeVectorLength(subtractVectors(*probeHit, *clickedHit));
    const double shiftMeters = std::hypot(world.pendingGpuShiftEastMeters, world.pendingGpuShiftNorthMeters);
    std::printf(
        "[test-fast] #173 %s: shift=%.3f m origin error=%.7f m direction error=%.3e hit error=%.7f m\n",
        useLiveFlight ? "boosted flight" : "diagonal reanchor", shiftMeters, originErrorMeters, directionError, hitErrorMeters
    );
    // At 25 km the FP32 local height has a 1.953 mm spacing. The sphere hit also includes direction rounding over 27 km.
    return shiftMeters > 300.0 && originErrorMeters < 0.002 && directionError < 2.0e-7 && hitErrorMeters < 0.01;
}

} // namespace

bool verifyTeleportRayReanchor() {
    const bool liveFlightIsStable = verifyQueuedTeleportAfterMovement(true);
    const bool diagonalReanchorIsStable = verifyQueuedTeleportAfterMovement(false);
    return liveFlightIsStable && diagonalReanchorIsStable;
}

} // namespace derivean::application::test
