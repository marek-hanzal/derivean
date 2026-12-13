#pragma once

#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet/schema/PlanetState.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>

namespace derivean::application {

[[nodiscard]] inline bool matchesPlanetGeometry(const simulation::planet::PlanetState& planet,
                                                const render::world::PlanetSurfaceMap& map) noexcept {
    return planet.grid && planet.grid == map.grid && planet.materials && map.inventory &&
           planet.materials->inventory == map.inventory && map.inventory->grid == map.grid &&
           planet.materials->hydrostaticProfile == map.hydrostaticProfile &&
           (map.hydrostaticProfile ? render::world::hasHydrostaticLayers(map)
                                   : !map.hydrostatics && render::world::isEmptyPlanetSurfaceMapLayer(map.gravity) &&
                                         render::world::isEmptyPlanetSurfaceMapLayer(map.pressure)) &&
           render::world::coversPlanetGrid(map.cellArea, *map.grid) &&
           render::world::coversPlanetGrid(map.cellVolume, *map.grid) &&
           render::world::coversPlanetGrid(map.material, *map.grid) && !map.materialLegend.empty() &&
           std::ranges::all_of(render::world::materialQuantities, [&](const auto& quantity) {
               const auto& layer = map.*quantity.layer;
               return quantity.requiresPressure && !map.hydrostatics
                          ? render::world::isEmptyPlanetSurfaceMapLayer(layer)
                          : render::world::coversPlanetGrid(layer, *map.grid);
           });
}

[[nodiscard]] inline bool matchesPlanetSunlight(const simulation::planet::PlanetState& planet,
                                                const render::world::PlanetSurfaceMapLayer& irradiance,
                                                const render::world::PlanetSurfaceMapLayer& energy) noexcept {
    if (!planet.grid || !render::world::coversPlanetGrid(irradiance, *planet.grid) ||
        irradiance.values != planet.incidentSolarIrradianceWattsPerSquareMeter) {
        return false;
    }
    if (!planet.incidentSolarEnergy) {
        return render::world::isEmptyPlanetSurfaceMapLayer(energy);
    }
    const auto duration = readSolarEnergyIntervalSeconds(planet);
    return duration && *duration == energy.durationSeconds && render::world::coversPlanetGrid(energy, *planet.grid) &&
           energy.values == planet.incidentSolarEnergy->joulesPerSquareMeter;
}

[[nodiscard]] inline std::optional<render::world::PlanetSurfaceMap> buildPlanetSessionMap(
    const simulation::planet::PlanetState& planet, std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
    std::uint64_t snapshotRevision, double depthMeters = 0.) {
    if (!planet.grid || !planet.materials || !planet.materials->inventory ||
        planet.materials->inventory->grid != planet.grid) {
        return {};
    }
    auto map = render::world::buildPlanetSurfaceMap(planet.grid, visualRevision, worldRunIdentifier, snapshotRevision,
                                                    planet.incidentSolarIrradianceWattsPerSquareMeter,
                                                    planet.materials->inventory, planet.materials->hydrostaticProfile,
                                                    depthMeters);
    if (const auto& energy = planet.incidentSolarEnergy) {
        map.solarEnergy = render::world::buildSolarEnergyLayer(energy->joulesPerSquareMeter, energy->durationSeconds);
    }
    if (!matchesPlanetGeometry(planet, map) || !matchesPlanetSunlight(planet, map.solarIrradiance, map.solarEnergy)) {
        return {};
    }
    return map;
}

} // namespace derivean::application
