#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface/MaterialMapFixture.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application::test {

template <typename CheckPixel>
bool verifyMaterialLayers(render::world::PlanetSurfaceMap& map, const CheckPixel& checkPixel) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    const auto inventory = materialMapFixture(map.grid);
    map = buildPlanetSurfaceMap(map.grid, map.visualRevision + 1, 1, 1, {}, inventory);
    const auto empty = readMapMaterial(map, 0);
    const auto unavailable = readMapMaterial(map, map.grid->totalCellCount - 1);
    if (empty.state != world::MaterialState::Empty || empty.densityKilogramsPerCubicMeter != 0. ||
        empty.specificInternalEnergyJoulesPerKilogram || unavailable.state != world::MaterialState::Unavailable ||
        unavailable.densityKilogramsPerCubicMeter || unavailable.specificInternalEnergyJoulesPerKilogram) {
        return false;
    }
    for (auto mode : {Material, Density, SpecificInternalEnergy}) {
        const auto* layer = selectPlanetSurfaceMapLayer(map, mode);
        if (!layer || layer->colors.front() == layer->colors.back() || !checkPixel(mode)) {
            return false;
        }
    }

    // Keep the grid, depth, mode and revision while replacing the stock. The cached color must change.
    const auto missing =
        std::make_shared<const world::MaterialInventory>(world::makeInventory(map.grid, {}, {}, {}).value());
    map = buildPlanetSurfaceMap(map.grid, map.visualRevision, 1, 1, {}, missing);
    if (!checkPixel(SpecificInternalEnergy)) {
        return false;
    }
    map = buildPlanetSurfaceMap(map.grid, map.visualRevision, 1, 1, {}, inventory);
    if (!checkPixel(SpecificInternalEnergy)) {
        return false;
    }
    const auto uniform = [&](auto mode) {
        const auto* layer = selectPlanetSurfaceMapLayer(map, mode);
        return layer &&
               std::ranges::all_of(layer->colors,
                                   [&](auto color) {
                                       return color == layer->colors.front();
                                   }) &&
               checkPixel(mode);
    };
    if (!setVolumeDepth(map, .001) || map.materialLegend.size() != 1 || !uniform(Material) || !uniform(Density) ||
        !uniform(SpecificInternalEnergy)) {
        return false;
    }
    const auto rock = readMapMaterial(map, 5);
    const auto rockColor = map.material.colors.front();
    const auto rockDensity = map.density.colors.front();
    const auto rockEnergy = map.specificInternalEnergy.colors.front();
    if (rock.identity != world::MaterialIdentity{"silicate", 1} || !setVolumeDepth(map, map.grid->planetRadiusMeters)) {
        return false;
    }
    const auto metal = readMapMaterial(map, 5);
    return metal.identity == world::MaterialIdentity{"metal", 1} && map.material.colors.front() != rockColor &&
           map.density.colors.front() != rockDensity && map.specificInternalEnergy.colors.front() != rockEnergy &&
           uniform(Material) && uniform(Density) && uniform(SpecificInternalEnergy);
}

} // namespace derivean::application::test
