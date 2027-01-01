#pragma once

#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"

#include <optional>

namespace derivean::engine::surfaceInspection {

// Validated parameters decoded from an MCP game_inspect_surface_point invocation.
struct ResolvedSurfaceInspectionRequest {
    bool geographicMode = false;
    double firstCoordinate = 0.5;
    double secondCoordinate = 0.5;
    double maximumDistanceMeters = defaultSurfaceInspectionMaximumDistanceMeters;
    std::optional<bool> showOverlay;
};

} // namespace derivean::engine::surfaceInspection
