#pragma once

#include <vector>

namespace derivean::engine::surfaceExplorer {

// Per-column authoritative surface water depth, equipotential water elevation, and sea-ice cover for 3D & orbital
// views.
struct SurfaceHydrosphereReliefFields {
    std::vector<float> cellWaterDepthMeters;
    std::vector<double> cellWaterSurfaceElevationMeters;
    std::vector<float> cellSurfaceIceFraction;
    std::vector<float> cellSeaIceThicknessMeters;
};

} // namespace derivean::engine::surfaceExplorer
