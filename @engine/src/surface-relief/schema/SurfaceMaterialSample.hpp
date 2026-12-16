#pragma once

#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceMaterialSample {
    SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    StratigraphicColumnSample stratigraphy{};
    std::uint32_t nearestColumnIndex = 0U;
    std::uint32_t triangleIndex = 0U;
};

} // namespace derivean::engine::surfaceExplorer
