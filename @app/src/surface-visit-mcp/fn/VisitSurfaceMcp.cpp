#include "surface-visit-mcp/fn/VisitSurfaceMcp.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-control-mcp/fn/SurfaceCommand.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <cmath>
#include <nlohmann/json.hpp>

namespace derivean::application {
namespace {

constexpr double maximumLatitudeDegrees = 90.0;
constexpr double maximumLongitudeDegrees = 180.0;

bool validAngle(const nlohmann::json& arguments, const char* name, double limitDegrees) {
    const auto value = arguments.find(name);
    return value != arguments.end() && value->is_number() && std::abs(value->get<double>()) <= limitDegrees;
}

} // namespace

nlohmann::json surfaceVisitProperties() {
    auto properties = surfaceCommandProperties();
    properties["latitudeDegrees"] = {{"type", "number"},
                                     {"minimum", -maximumLatitudeDegrees},
                                     {"maximum", maximumLatitudeDegrees},
                                     {"description", "North-positive geographic latitude."}};
    properties["longitudeDegrees"] = {{"type", "number"},
                                      {"minimum", -maximumLongitudeDegrees},
                                      {"maximum", maximumLongitudeDegrees},
                                      {"description", "East-positive geographic longitude."}};
    return properties;
}

const char* visitSurfaceMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments) {
    if (session.launchMode != PlanetLaunchMode::GenerationInspector ||
        !(simulation::chronology::isPlanetGenerationComplete(session.timeline.confirmedClock) ||
          engine::surfaceExplorer::hasDetailedTerrain(session.terrain.get()))) {
        return "Use --generation-inspector and wait for committed terrain or the end of generation.";
    }
    if (const auto* error = checkSurfaceCommand(session, arguments)) {
        return error;
    }
    if (arguments.size() != 6 || !validAngle(arguments, "latitudeDegrees", maximumLatitudeDegrees) ||
        !validAngle(arguments, "longitudeDegrees", maximumLongitudeDegrees) || !arguments.contains("yawDegrees") ||
        !arguments.contains("pitchDegrees")) {
        return "Supply only the two identifiers and numeric latitudeDegrees, longitudeDegrees, yawDegrees and "
               "pitchDegrees within the ranges in tools/list.";
    }

    const auto direction = simulation::sphere::computeDirectionFromGeographicDegrees(
        arguments.at("latitudeDegrees").get<double>(), arguments.at("longitudeDegrees").get<double>());
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    auto destination = engine::surfaceExplorer::relocateSurfaceExplorer(
        session.explorer, {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, radiusMeters);
    aimSurfaceCamera(destination, radiusMeters, direction, arguments);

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
