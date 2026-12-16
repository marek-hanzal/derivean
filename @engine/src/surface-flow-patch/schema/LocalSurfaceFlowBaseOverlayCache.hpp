#pragma once

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative base planetary surface fields cached across the 128 x 128 neighborhood snapshot window
// around a canonical world tile so 60 Hz snapshot publication needs zero Delaunay lookups.
struct LocalSurfaceFlowBaseOverlayCache {
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 0.0;
    std::vector<double> surfaceElevationMeters;
    std::vector<float> temperatureKelvin;
    std::vector<float> liquidMassFraction;
    std::vector<float> mobileDepthMeters;
    std::vector<glm::vec3> matteAlbedoRgb;
};

} // namespace derivean::engine::surfaceFlowPatch
