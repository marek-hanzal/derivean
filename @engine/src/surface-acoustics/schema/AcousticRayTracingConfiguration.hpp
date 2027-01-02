#pragma once

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"

#include <cstdint>

namespace derivean::engine::surfaceAcoustics {

// Configuration for real-time 16-32 ray 3D signed-distance acoustic tracing around the listener (#809).
struct AcousticRayTracingConfiguration {
    std::uint32_t rayCount = defaultAcousticRayCount;
    double maximumRayDistanceMeters = defaultAcousticRayMaximumDistanceMeters;
    double atmosphericTemperatureKelvin = standardReferenceTemperatureKelvin;
    double atmosphericPressureScale = 1.0;
    double meanSurfacePorosityFraction = 0.12;
    double meanSurfaceRoughnessFraction = 0.65;
    double meanSurfaceMoistureFraction = 0.0;
    std::uint64_t frameIndex = 0U;
    bool enableTemporalAzimuthRotation = false;
};

} // namespace derivean::engine::surfaceAcoustics
