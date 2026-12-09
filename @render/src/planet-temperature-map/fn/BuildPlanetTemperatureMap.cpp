#include "planet-temperature-map/fn/BuildPlanetTemperatureMap.hpp"

#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-temperature-map/fn/SurfaceTemperaturePalette.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>

namespace derivean::render::world {

PlanetTemperatureMap buildPlanetTemperatureMap(const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling) {
    const auto& grid = ::derivean::simulation::postImpact::postImpactPlanetGrid();
    const auto [low, high] = std::ranges::minmax(cooling.surfaceTemperaturesKelvin);
    PlanetTemperatureMap map{{}, {}, {}, low, high};
    for (std::size_t region = 0; region < map.directions.size(); ++region) {
        const auto& direction = grid.cellDirections[region];
        const double kelvin = cooling.surfaceTemperaturesKelvin[region];
        map.directions[region] = {glm::vec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ}, 0.0f};
        map.temperatureColors[region] = {surfaceTemperatureColor(high > low ? (kelvin - low) / (high - low) : 0.5), 1.0f};
        map.emissionColors[region] = {computeSurfaceEmissionRadiance(kelvin), 1.0f};
    }
    return map;
}

} // namespace derivean::render::world
