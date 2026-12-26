#pragma once

#include "surface-clutter/schema/SurfaceClutterInstance.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <vector>

namespace derivean::engine::surfaceClutter {

struct SurfaceClutterTileData {
    SurfaceClutterTileKey tileKey{};
    glm::dvec2 tileOriginChartMeters{0.0, 0.0};
    double tileSizeMeters = 16.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    std::vector<SurfaceClutterInstance> instances;

    [[nodiscard]] bool empty() const noexcept {
        return instances.empty();
    }
};

} // namespace derivean::engine::surfaceClutter
