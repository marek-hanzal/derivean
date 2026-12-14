#include "mcp/fn/LocalTerrainTools.hpp"

namespace derivean::application {
PlanetControl::Result editLocalTerrain(PlanetControl& planet, bool headless, const nlohmann::json& arguments) {
    if (planet.mapActive()) {
        return std::unexpected("Close the map before changing local terrain.");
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
