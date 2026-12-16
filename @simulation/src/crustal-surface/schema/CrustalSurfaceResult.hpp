#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct CrustalSurfaceResult {
    CrustalSurfaceState state;
    double platenessMetric = 0.0;
    double rigidInteriorAreaFraction = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double totalEmplacedSurfaceFluidVolumeCubicMeters = 0.0;
    double surfaceFluidVolumeConservationRelativeError = 0.0;
    double unfinishedSurfaceFluidVolumeCubicMeters = 0.0;
    double unfinishedSurfaceFluidSpreadDurationSeconds = 0.0;
    double totalRequestedVolatileVolumeCubicMeters = 0.0;
    double totalCondensedVolatileVolumeCubicMeters = 0.0;
    double totalUncondensedVolatileVolumeCubicMeters = 0.0;
    double delaminatedCrustVolumeCubicMeters = 0.0;
    double delaminatedCrustMassKilograms = 0.0;
    double thermallyAblatedCrustVolumeCubicMeters = 0.0;
    double thermallyAblatedCrustMassKilograms = 0.0;
    double peakSurfaceReliefMeters = 0.0;
    double meanImpactFluencePerSquareKilometer = 0.0;
    std::uint32_t survivingMacroCraterCount = 0U;
    std::uint32_t newlyBakedBasinCount = 0U;
    std::uint32_t stepBolideCount = 0U;
    double stepImpactorAccretedMassKilograms = 0.0;
    double stepImpactorDeliveredKineticEnergyJoules = 0.0;
    double stepImpactMeltVolumeCubicMeters = 0.0;
    std::uint32_t picardIterationsCompleted = 0U;
    std::uint32_t totalLinearSolverIterations = 0U;
};

} // namespace derivean::simulation::crustalSurface
