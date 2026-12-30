#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Decomposes an authoritative planetary ocean/coastline surface point into true solid seabed/land elevation,
// local liquid water column depth, dry seabed albedo, floating sea-ice overlay, and local JONSWAP wind-wave state.
struct OceanAndSeaIceSurfaceDecomposition {
    double solidBedElevationMeters = 0.0;
    double effectiveWaterDepthMeters = 0.0;
    // Unclamped planetary equilibrium water column depth preserved when the 16 m local SWE patch updates
    // effectiveWaterDepthMeters over deep ocean.
    double planetaryWaterDepthMeters = 0.0;
    double waterSurfaceReferenceElevationMeters = 0.0;
    // C^0-continuous proximity weight in [0, 1] derived from wetWeightSum (strictly 0.0 at dry Delaunay edges
    // where wetWeightSum <= 0.08) so coastal backwater relaxation has zero discontinuity across triangle boundaries.
    double nearbyWaterWeight = 0.0;
    double liquidWaveDisplacementMeters = 0.0;
    double seaIceFreeboardDeltaMeters = 0.0;
    double seaIceDraftMeters = 0.0;
    float seaIceBlendWeight = 0.0f;
    float seabedWetnessFraction = 1.0f;
    float seaIceConcentrationFraction = 0.0f;
    float seaIceThicknessMeters = 0.0f;
    float marginalIcePenetrationMeters = 0.0f;
    float effectiveFloeDiameterMeters = 0.0f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    float oceanSurfaceGravityMetersPerSecondSquared = 9.80665f;
    glm::vec3 dryBedAlbedoRgb{0.0f};
    glm::vec3 seaIceSurfaceAlbedoRgb{0.0f};
    glm::vec3 oceanDominantWaveDirectionUnit{0.0f};
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
};

} // namespace derivean::engine::surfaceExplorer
