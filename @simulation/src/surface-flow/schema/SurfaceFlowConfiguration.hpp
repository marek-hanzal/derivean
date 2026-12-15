#pragma once

#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <cstdint>

namespace derivean::simulation::surfaceFlow {

struct SurfaceFlowConfiguration {
    double minimumMobileDepthMeters = defaultMinimumMobileDepthMeters;
    double wettingThresholdMeters = defaultWettingThresholdMeters;
    double minimumSurfaceThermalSkinMeters = defaultSurfaceThermalSkinMeters;
    double turbulentDragCoefficient = defaultTurbulentDragCoefficient;
    double solidificationLockLiquidFraction = defaultSolidificationLockLiquidFraction;
    double remeltingUnlockLiquidFraction = defaultRemeltingUnlockLiquidFraction;
    double solidificationRatePerSecond = defaultSolidificationRatePerSecond;
    double spaceTemperatureKelvin = defaultSpaceSinkTemperatureKelvin;
    double conjugateGradientRelativeTolerance = defaultConjugateGradientRelativeTolerance;
    std::uint32_t maximumConjugateGradientIterations = defaultMaximumConjugateGradientIterations;
    double volumeConservationRelativeTolerance = defaultVolumeConservationRelativeTolerance;
    bool enableThermalEvolution = true;
    bool enablePhaseExchange = true;
    bool enableViscousHeating = true;
    bool coolDryBedSurface = false;
};

} // namespace derivean::simulation::surfaceFlow
