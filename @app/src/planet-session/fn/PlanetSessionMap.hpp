#pragma once

#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-support-map/fn/PrepareSupportLayer.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet/schema/PlanetState.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>

namespace derivean::application {

[[nodiscard]] inline bool matchesPlanetMantle(const simulation::planet::PlanetState& planet,
                                              const render::world::PlanetSurfaceMap& map) {
    const auto& flow = map.mantleFlow;
    if (!planet.grid || !planet.materials || planet.materials->mantleFlow != flow) {
        return false;
    }
    if (flow) {
        if (!engine::coversMantleGrid(*flow, *planet.grid) || simulation::time::computeSimulationClockDifferenceSeconds(
                                                                  planet.clock, flow->start) != flow->durationSeconds) {
            return false;
        }
        if (flow->plateSurvey && !render::world::hasPlateSurvey(map)) {
            return false;
        }
        if (render::world::intersectsMantle(map, map.volumeDepthMeters)) {
            return render::world::hasMantleLayers(map);
        }
    }
    return map.mantleLayerIndices.empty() && render::world::isEmptyPlanetSurfaceMapLayer(map.radialVelocity) &&
           render::world::isEmptyPlanetSurfaceMapLayer(map.mixingHeat);
}

[[nodiscard]] inline bool matchesSurfaceHeight(const render::world::PlanetSurfaceMap& map) {
    if (!map.grid || !map.inventory || !render::world::coversPlanetGrid(map.surfaceHeight, *map.grid)) {
        return false;
    }
    const auto& offsets = map.inventory->surfaceDisplacementsMeters;
    return offsets.empty() ? std::ranges::all_of(map.surfaceHeight.values,
                                                 [](double height) {
                                                     return height == 0.;
                                                 })
                           : map.surfaceHeight.values == offsets;
}

[[nodiscard]] inline bool matchesPlanetGeometry(const simulation::planet::PlanetState& planet,
                                                const render::world::PlanetSurfaceMap& map) {
    return planet.grid && planet.grid == map.grid && planet.materials && map.inventory &&
           planet.materials->inventory == map.inventory && map.inventory->grid == map.grid &&
           planet.materials->faultSurvey == map.faultSurvey &&
           (!map.faultSurvey || render::world::hasFaultSurvey(map)) &&
           planet.materials->hydrostaticProfile == map.hydrostaticProfile && matchesPlanetMantle(planet, map) &&
           (map.hydrostaticProfile ? render::world::hasHydrostaticLayers(map)
                                   : !map.hydrostatics && render::world::isEmptyPlanetSurfaceMapLayer(map.gravity) &&
                                         render::world::isEmptyPlanetSurfaceMapLayer(map.pressure)) &&
           (render::world::isEmptyPlanetSurfaceMapLayer(map.shearStrength) ||
            render::world::selectPlanetSurfaceMapLayer(map,
                                                       engine::camera::OrbitalDiagnosticOverlayMode::ShearStrength)) &&
           (render::world::isEmptyPlanetSurfaceMapLayer(map.shellThickness) ||
            render::world::selectPlanetSurfaceMapLayer(map,
                                                       engine::camera::OrbitalDiagnosticOverlayMode::ShellThickness)) &&
           matchesSurfaceHeight(map) && render::world::coversPlanetGrid(map.cellArea, *map.grid) &&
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
    std::uint64_t snapshotRevision, double depthMeters = 0.,
    engine::camera::OrbitalDiagnosticOverlayMode mode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface) {
    if (!planet.grid || !planet.materials || !planet.materials->inventory ||
        planet.materials->inventory->grid != planet.grid) {
        return {};
    }
    auto map = render::world::buildPlanetSurfaceMap(planet.grid, visualRevision, worldRunIdentifier, snapshotRevision,
                                                    planet.incidentSolarIrradianceWattsPerSquareMeter,
                                                    planet.materials->inventory, planet.materials->hydrostaticProfile,
                                                    depthMeters, planet.materials->mantleFlow);
    map.faultSurvey = planet.materials->faultSurvey;
    if (const auto& energy = planet.incidentSolarEnergy) {
        map.solarEnergy = render::world::buildSolarEnergyLayer(energy->joulesPerSquareMeter, energy->durationSeconds);
    }
    if (!render::world::prepareSupportLayer(map, mode) || !matchesPlanetGeometry(planet, map) ||
        !matchesPlanetSunlight(planet, map.solarIrradiance, map.solarEnergy)) {
        return {};
    }
    return map;
}

} // namespace derivean::application
