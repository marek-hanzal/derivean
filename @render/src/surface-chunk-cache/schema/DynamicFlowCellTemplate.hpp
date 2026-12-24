#pragma once

#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::render::world {

inline constexpr std::uint32_t invalidLocalFlowCellIndex = std::numeric_limits<std::uint32_t>::max();

struct DynamicFlowCellTemplate {
    std::uint32_t southWestIndex = invalidLocalFlowCellIndex;
    float weightEast = 0.0f;
    float weightSouth = 0.0f;
    float blendWeight = 0.0f;
    double baseElevationMeters = 0.0;
    float baseTemperatureKelvin = 0.0f;
    float baseMoltenBulkTemperatureKelvin = 0.0f;
    glm::vec3 baseMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
    glm::dvec3 surfaceDirectionUnit{0.0, 0.0, 0.0};
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
    engine::surfaceExplorer::SurfaceOpticalProperties baseOpticalProperties{};
};

} // namespace derivean::render::world
