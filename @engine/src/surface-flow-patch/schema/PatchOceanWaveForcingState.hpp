#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative planetary ocean wind-wave forcing state captured from OceanAndSeaIceSurfaceDecomposition during tile
// initialization for Flather (1976) Riemann-characteristic open-boundary wave injection.
struct PatchOceanWaveForcingState {
    double significantWaveHeightMeters = 0.0;
    double peakWavePeriodSeconds = 0.0;
    glm::dvec3 dominantWaveDirectionUnit{0.0, 0.0, 0.0};
    double seaIceConcentrationFraction = 0.0;
    double seaIceThicknessMeters = 0.0;
    double marginalIcePenetrationMeters = 0.0;
    bool valid = false;
};

} // namespace derivean::engine::surfaceFlowPatch
