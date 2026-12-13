#include "surface-visit-mcp/fn/VisitSurfaceMcp.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <nlohmann/json.hpp>
#include <numbers>

namespace derivean::application {
namespace {

constexpr double maximumLatitudeDegrees = 90.0;
constexpr double maximumLongitudeDegrees = 180.0;
constexpr double maximumYawDegrees = 360.0;
constexpr double maximumPitchDegrees = 89.0;

bool validAngle(const nlohmann::json& arguments, const char* name, double limitDegrees) {
    const auto value = arguments.find(name);
    return value != arguments.end() && value->is_number() && std::abs(value->get<double>()) <= limitDegrees;
}

void aimAtBearing(engine::surfaceExplorer::SurfaceExplorer& destination, double radiusMeters,
                  const world::Vector3Double& direction, double yawDegrees, double pitchDegrees) {
    using namespace engine::surfaceExplorer;
    // Nearby landings retain the voxel chart. Its horizontal axes can differ from geographic east and north.
    world::Vector3Double east, north;
    world::computeGeographicEastNorthTangents(direction, east, north);
    const auto view = readSurfaceExplorerView(destination, radiusMeters);
    const auto right = surfaceDirectionToWorld(destination, view.right);
    const double northOffset =
        std::atan2(glm::dot(right, glm::dvec3{north.coordinateX, north.coordinateY, north.coordinateZ}),
                   glm::dot(right, glm::dvec3{east.coordinateX, east.coordinateY, east.coordinateZ}));
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    turnSurfaceExplorer(destination, northOffset + yawDegrees * radiansPerDegree,
                        pitchDegrees * radiansPerDegree - destination.pitchRadians);
}

} // namespace

nlohmann::json surfaceVisitProperties() {
    const auto angle = [](double limit, const char* description) {
        return nlohmann::json{
            {"type", "number"}, {"minimum", -limit}, {"maximum", limit}, {"description", description}};
    };
    return {
        {"worldRunIdentifier", {{"type", "integer"}, {"minimum", 1}}},
        {"snapshotRevision", {{"type", "integer"}, {"minimum", 1}}},
        {"latitudeDegrees", angle(maximumLatitudeDegrees, "North-positive geographic latitude.")},
        {"longitudeDegrees", angle(maximumLongitudeDegrees, "East-positive geographic longitude.")},
        {"yawDegrees",
         angle(maximumYawDegrees,
               "Absolute bearing clockwise from north. East is 90. At poles use the prime meridian basis.")},
        {"pitchDegrees", angle(maximumPitchDegrees, "Elevation above the local horizon. Negative looks down.")},
    };
}

const char* visitSurfaceMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments) {
    if (session.launchMode != PlanetLaunchMode::GenerationInspector ||
        !simulation::chronology::isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        return "Use --generation-inspector and finish generation before visiting the surface.";
    }
    const auto matches = [&](const char* name, std::uint64_t expected) {
        const auto value = arguments.find(name);
        return value != arguments.end() && value->is_number_unsigned() && value->get<std::uint64_t>() == expected;
    };
    if (!matches("worldRunIdentifier", session.worldRunIdentifier) ||
        !matches("snapshotRevision", session.snapshotRevision)) {
        return "Supply the confirmed worldRunIdentifier and snapshotRevision.";
    }
    if (arguments.size() != 6 || !validAngle(arguments, "latitudeDegrees", maximumLatitudeDegrees) ||
        !validAngle(arguments, "longitudeDegrees", maximumLongitudeDegrees) ||
        !validAngle(arguments, "yawDegrees", maximumYawDegrees) ||
        !validAngle(arguments, "pitchDegrees", maximumPitchDegrees)) {
        return "Supply only the two identifiers and numeric latitudeDegrees, longitudeDegrees, yawDegrees and "
               "pitchDegrees within the ranges in tools/list.";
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

    const auto direction = simulation::sphere::computeDirectionFromGeographicDegrees(
        arguments.at("latitudeDegrees").get<double>(), arguments.at("longitudeDegrees").get<double>());
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    auto destination = engine::surfaceExplorer::relocateSurfaceExplorer(
        session.explorer, {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, radiusMeters);
    aimAtBearing(destination, radiusMeters, direction, arguments.at("yawDegrees").get<double>(),
                 arguments.at("pitchDegrees").get<double>());

    setSurfaceNavigationOpen(
        false, session.window, session.navigation, session.controls, destination, radiusMeters,
        input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight));
    session.teleport->cancel();
    session.controls.heldKeys.reset();
    session.explorer = destination;
    session.hasLanded = true;
    placePlayerAtCurrentTime(session);
    return nullptr;
}

} // namespace derivean::application
