#pragma once

#include "planet-probe/fn/DescribeAtmosphere.hpp"
#include "planet-probe/fn/DescribeMaterial.hpp"
#include "planet/schema/PlanetState.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/Volume.hpp"

#include <nlohmann/json.hpp>

#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::application {

// Only the requested column includes the full profile. Neighbors and rankings
// share the compact column summary, and the core is reported once per planet.
[[nodiscard]] inline const char* appendPlanetColumnReadings(nlohmann::json& payload,
                                                            const simulation::planet::PlanetState& state,
                                                            std::uint32_t cellIndex) {
    const auto& grid = *state.grid;
    const auto& materials = *state.materials;
    if (materials.atmosphere.columns.size() != grid.totalCellCount || materials.magmaOcean.layers.empty()) {
        return "Planet columns unavailable for the active grid.";
    }
    auto layers = nlohmann::json::array();
    for (const auto& layer : materials.magmaOcean.layers) {
        if (layer.cells.size() != grid.totalCellCount) {
            return "Mantle layer unavailable for the active grid.";
        }
        const auto& shell = layer.shell;
        const auto& cell = layer.cells[cellIndex];
        const auto address = world::columnAddress(grid, layer.radialIndex, cellIndex);
        const double volume = world::volumeCubicMeters(grid, address) +
                              world::surfaceVolumeChangeCubicMeters(*materials.inventory, address);
        const double displacement = world::surfaceDisplacementMeters(*materials.inventory, address);
        const auto view = world::materialAt(*materials.inventory, address);
        auto portions = simulation::planet::describePortions(materials, view);
        if (portions.is_null() || portions.empty()) {
            return "Missing silicate reading for this volume.";
        }
        layers.push_back({
            {"outerRadiusMeters", shell.outerRadiusMeters + displacement},
            {"referenceOuterRadiusMeters", shell.outerRadiusMeters},
            {"pressurePascals", cell.pressurePascals},
            {"pressureAnomalyPascals", cell.pressurePascals - shell.samplePressurePascals},
            {"speedMetersPerSecond", cell.speedMetersPerSecond},
            {"innerRadiusMeters", shell.innerRadiusMeters},
            {"sampleRadiusMeters", shell.sampleRadiusMeters},
            {"volumeCubicMeters", volume},
            {"outerPressurePascals", shell.outerPressurePascals},
            {"innerPressurePascals", shell.innerPressurePascals},
            {"samplePressurePascals", shell.samplePressurePascals},
            {"gravityMetersPerSecondSquared", shell.gravityMetersPerSecondSquared},
            {"referenceDensityKilogramsPerCubicMeter", shell.referenceDensityKilogramsPerCubicMeter},
            {"temperatureKelvin", cell.temperatureKelvin},
            {"bulkDensityKilogramsPerCubicMeter", cell.bulkDensityKilogramsPerCubicMeter},
            {"densityAnomalyKilogramsPerCubicMeter", cell.densityAnomalyKilogramsPerCubicMeter},
            {"buoyancyMetersPerSecondSquared", cell.buoyancyMetersPerSecondSquared},
            {"portions", std::move(portions)},
        });
    }
    const auto& gas = materials.atmosphere.columns[cellIndex];
    payload["atmosphereColumn"] =
        simulation::planet::describeAtmosphereColumn(gas, grid.cellAreasSquareMeters[cellIndex]);
    payload["surfaceDisplacementMeters"] = materials.inventory->surfaceDisplacementsMeters.empty()
                                               ? 0.
                                               : materials.inventory->surfaceDisplacementsMeters.at(cellIndex);
    payload["interiorLayers"] = std::move(layers);
    return nullptr;
}

} // namespace derivean::application
