#pragma once

#include <vector>

namespace derivean::engine::surfaceExplorer {

// Per-column authoritative surface water depth, equipotential water elevation, sea-ice cover, and JONSWAP wind-wave
// sea-state fields for 3D & orbital views.
struct SurfaceHydrosphereReliefFields {
    double surfaceGravityMetersPerSecondSquared = 9.80665;
    std::vector<float> cellWaterDepthMeters;
    std::vector<double> cellWaterSurfaceElevationMeters;
    std::vector<float> cellSurfaceIceFraction;
    std::vector<float> cellSeaIceThicknessMeters;
    std::vector<float> cellOceanSignificantWaveHeightMeters;
    std::vector<float> cellOceanPeakWavePeriodSeconds;
    std::vector<float> cellOceanWindDirectionX;
    std::vector<float> cellOceanWindDirectionY;
    std::vector<float> cellOceanWindDirectionZ;
    std::vector<float> cellMarginalIcePenetrationMeters;
    std::vector<float> cellSeaIceFlexuralBreakupFraction;
};

} // namespace derivean::engine::surfaceExplorer
