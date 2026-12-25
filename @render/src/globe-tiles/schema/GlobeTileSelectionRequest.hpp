#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// View parameters describing either the 3D perspective orbital globe or the 2:1 equirectangular flat map for
// main-thread coarse-to-fine quadtree tile visibility and level-of-detail selection.
struct GlobeTileSelectionRequest {
    bool flatMapEnabled = false;
    glm::dvec3 cameraPositionUnits{0.0, 0.0, 42.0};
    glm::dvec3 cameraRightDirection{1.0, 0.0, 0.0};
    glm::dvec3 cameraUpDirection{0.0, 1.0, 0.0};
    glm::dvec3 cameraForwardDirection{0.0, 0.0, -1.0};
    double globeRadiusUnits = 6.371;
    double viewportAspectRatio = 16.0 / 9.0;
    double tangentHalfFieldOfView = 0.286745;
    double flatCenterLongitudeRadians = 0.0;
    double flatCenterLatitudeRadians = 0.0;
    glm::dvec2 flatMapClipScale{1.0, 1.0};
    std::uint32_t viewportWidthPixels = 1280U;
    std::uint32_t viewportHeightPixels = 720U;
    std::uint32_t maximumDesiredTiles = globeTileDefaultMaximumDesiredTiles;
};

} // namespace derivean::render::world
