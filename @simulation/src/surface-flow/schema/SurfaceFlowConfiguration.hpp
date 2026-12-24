#pragma once

#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <cstdint>

namespace derivean::simulation::surfaceFlow {

struct SurfaceFlowConfiguration {
    double minimumMobileDepthMeters = defaultMinimumMobileDepthMeters;
    double wettingThresholdMeters = defaultWettingThresholdMeters;
    double minimumSurfaceThermalSkinMeters = defaultSurfaceThermalSkinMeters;
    double turbulentDragCoefficient = defaultTurbulentDragCoefficient;
    double spaceTemperatureKelvin = defaultSpaceSinkTemperatureKelvin;
    double conjugateGradientRelativeTolerance = defaultConjugateGradientRelativeTolerance;
    std::uint32_t maximumConjugateGradientIterations = defaultMaximumConjugateGradientIterations;
    double volumeConservationRelativeTolerance = defaultVolumeConservationRelativeTolerance;
    // Casulli & Cattani (1994) semi-implicit free-surface weighting theta in [0.5, 1.0]; 1.0 preserves backward Euler.
    double freeSurfaceImplicitnessTheta = 1.0;
    bool enableThermalEvolution = true;
    bool enablePhaseExchange = true;
    bool enableViscousHeating = true;
    bool coolDryBedSurface = false;
};

} // namespace derivean::simulation::surfaceFlow
