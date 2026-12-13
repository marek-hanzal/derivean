#include "surface-control-mcp/fn/SurfaceCommand.hpp"

#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <nlohmann/json.hpp>
#include <numbers>

namespace derivean::application {
namespace {

constexpr double maximumYawDegrees = 360.0;
constexpr double maximumPitchDegrees = 89.0;

} // namespace

nlohmann::json surfaceCommandProperties() {
    return {
        {"worldRunIdentifier", {{"type", "integer"}, {"minimum", 1}}},
        {"snapshotRevision", {{"type", "integer"}, {"minimum", 1}}},
        {"yawDegrees",
         {{"type", "number"},
          {"minimum", -maximumYawDegrees},
          {"maximum", maximumYawDegrees},
          {"description",
           "Absolute bearing clockwise from north. East is 90. At poles use the prime meridian basis."}}},
        {"pitchDegrees",
         {{"type", "number"},
          {"minimum", -maximumPitchDegrees},
          {"maximum", maximumPitchDegrees},
          {"description", "Elevation above the local horizon. Negative looks down."}}},
    };
}

const char* checkSurfaceCommand(const PlanetSurfaceSessionState& session, const nlohmann::json& arguments) {
    const auto matches = [&](const char* name, std::uint64_t expected) {
        const auto value = arguments.find(name);
        return value != arguments.end() && value->is_number_unsigned() && value->get<std::uint64_t>() == expected;
    };
    if (!matches("worldRunIdentifier", session.worldRunIdentifier) ||
        !matches("snapshotRevision", session.snapshotRevision)) {
        return "Supply the confirmed worldRunIdentifier and snapshotRevision.";
    }
    const auto validAngle = [&](const char* name, double limitDegrees) {
        const auto value = arguments.find(name);
        return value == arguments.end() || (value->is_number() && std::abs(value->get<double>()) <= limitDegrees);
    };
    if (!validAngle("yawDegrees", maximumYawDegrees) || !validAngle("pitchDegrees", maximumPitchDegrees)) {
        return "Expected numeric yawDegrees and pitchDegrees within the ranges in tools/list.";
    }
    if (!isPlanetTimelineIdle(session) || session.queuedJump || session.failed ||
        engine::hasUnfinishedTick(session.timeline) || session.planetWorker->pendingStepProgressFraction()) {
        return "Pause and wait for a ready planet with no pending tick.";
    }
    // A reset can retire the movement timeline while the previous worker is still returning a result.
    if (!playerStopped(session) || session.playerMotionFailed || session.playerWorker->pending() ||
        session.controls.teleportRequested || session.teleport->pending() ||
        session.navigation.landingConfirmedByAction) {
        return "Wait for player movement and any pending landing to finish successfully.";
    }
    return nullptr;
}

void aimSurfaceCamera(engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                      const world::Vector3Double& direction, const nlohmann::json& arguments) {
    using namespace engine::surfaceExplorer;
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    double turn = 0.0;
    if (arguments.contains("yawDegrees")) {
        // Nearby landings retain the voxel chart. Its horizontal axes can differ from geographic east and north.
        world::Vector3Double east, north;
        world::computeGeographicEastNorthTangents(direction, east, north);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto right = surfaceDirectionToWorld(explorer, view.right);
        const double northOffset =
            std::atan2(glm::dot(right, glm::dvec3{north.coordinateX, north.coordinateY, north.coordinateZ}),
                       glm::dot(right, glm::dvec3{east.coordinateX, east.coordinateY, east.coordinateZ}));
        turn = northOffset + arguments.at("yawDegrees").get<double>() * radiansPerDegree;
    }
    const double tilt = arguments.contains("pitchDegrees")
                            ? arguments.at("pitchDegrees").get<double>() * radiansPerDegree - explorer.pitchRadians
                            : 0.0;
    turnSurfaceExplorer(explorer, turn, tilt);
}

} // namespace derivean::application
