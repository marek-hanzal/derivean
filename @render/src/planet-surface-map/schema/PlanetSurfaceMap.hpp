#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/schema/RegionalLidLoad.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid;
    std::uint64_t visualRevision = 0U;
    std::vector<glm::vec4> emissionColors;
    PlanetSurfaceMapLayer temperature;
    PlanetSurfaceMapLayer elevation;
    PlanetSurfaceMapLayer lidLoad;
    PlanetSurfaceMapLayer geothermalHeatFlux;
    PlanetSurfaceMapLayer mantlePotentialTemperature;
    std::vector<std::optional<RegionalLidLoad>> strongestLidLoads;
    // Per-cell unit world-space tangent vector (xyz) and normalized visual strength in [0, 1] (w).
    std::vector<glm::vec4> tangentVectorsAndStrengths;
    // Per-undirected-edge sRGB overlay color (xyz) and screen-space stroke weight multiplier (w, 0 = hidden).
    std::vector<glm::vec4> edgeOverlayColorsAndWeights;
};

} // namespace derivean::render::world
