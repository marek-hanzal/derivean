#include "mcp/fn/LocalTerrainTools.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::application {
PlanetControl::Result editLocalTerrain(PlanetControl& planet, bool headless, const nlohmann::json& arguments) {
    // A minimized window can defer Play's first view past the first committed snapshot.
    if (planet.playPending()) {
        return std::unexpected("Wait for Play to open the first view before changing local terrain.");
    }
    if (const auto action = arguments.find("flyToSurface"); action != arguments.end()) {
        if (planet.mapActive() != (*action == "map")) {
            return std::unexpected("The requested surface view is not active.");
        }
        return planet.requestSurfaceFlight();
    }
    if (planet.mapActive()) {
        return std::unexpected("Close the map before changing local terrain.");
    }
    if (arguments.contains("flight")) {
        if (arguments.at("flight").get<bool>()) {
            return planet.enterFlight();
        }
        if (planet.flightActive()) {
            planet.leaveLocalTerrain();
        }
        return {};
    }
    if (const auto look = arguments.find("lookRadians"); look != arguments.end()) {
        return planet.moveFlight({.turnRightRadians = look->at(0), .lookUpRadians = look->at(1)});
    }
    if (arguments.contains("speedDoublings")) {
        return planet.moveFlight({.speedDoublings = arguments.at("speedDoublings")});
    }
    if (const auto travel = arguments.find("flySeconds"); travel != arguments.end()) {
        const double forward = travel->at(0);
        const double right = travel->at(1);
        const double outward = travel->at(2);
        // Equal signed times use the same normalized diagonal as simultaneously held keys.
        const double elapsed = std::max({std::abs(forward), std::abs(right), std::abs(outward)});
        if (!(elapsed > 0)) {
            return std::unexpected("Provide a nonzero flight duration.");
        }
        return planet.moveFlight({.forward = forward / elapsed,
                                  .right = right / elapsed,
                                  .outward = outward / elapsed,
                                  .elapsedSeconds = elapsed});
    }
    if (arguments.contains("enabled")) {
        if (arguments.at("enabled").get<bool>()) {
            return planet.localTerrainActive() ? PlanetControl::Result{} : planet.enterLocalTerrain();
        }
        planet.leaveLocalTerrain();
        return {};
    }
    if (const auto position = arguments.find("positionMeters"); position != arguments.end()) {
        return planet.enterLocalTerrain(world::Vector3Double{position->at(0), position->at(1), position->at(2)});
    }
    if (!planet.localTerrainActive()) {
        return std::unexpected("Enter the local terrain view first.");
    }
    if (const auto orbit = arguments.find("orbitRadians"); orbit != arguments.end()) {
        return planet.orbitLocalTerrain(orbit->at(0), orbit->at(1));
    }
    if (const auto pan = arguments.find("panMeters"); pan != arguments.end()) {
        return planet.panLocalTerrain(pan->at(0), pan->at(1));
    }
    if (const auto screen = arguments.find("screen"); screen != arguments.end()) {
        return headless ? planet.pickLocalTerrain(screen->at(0), screen->at(1))
                        : planet.pick(screen->at(0), screen->at(1));
    }
    if (arguments.contains("zoomFactor")) {
        return planet.zoomLocalTerrain(arguments.at("zoomFactor"));
    }
    return planet.setLocalTerrainDaylight(arguments.at("daylight"));
}
} // namespace derivean::application
