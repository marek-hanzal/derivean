#pragma once

#include "crustal-surface/schema/ColumnRecycledCrustMass.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <cstdint>
#include <vector>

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
    double subductedCrustVolumeCubicMeters = 0.0;
    double subductedCrustMassKilograms = 0.0;
    double subductionMantleRecycledVolumeCubicMeters = 0.0;
    double subductionMantleRecycledMassKilograms = 0.0;
    double arcEmplacedCrustVolumeCubicMeters = 0.0;
    double arcEmplacedCrustMassKilograms = 0.0;
    double degassedWaterMassKilograms = 0.0;
    double mantleRecycledWaterMassKilograms = 0.0;
    double accretedRidgeBasaltVolumeCubicMeters = 0.0;
    double accretedRidgeBasaltMassKilograms = 0.0;
    double channelFlowTransportedVolumeCubicMeters = 0.0;
    bool channelFlowAttemptedActiveStep = false;
    std::uint32_t channelFlowKktSignViolationCount = 0U;
    std::uint32_t channelFlowDonorClampSubstepCount = 0U;
    std::uint32_t channelFlowAiryOvershootSubstepCount = 0U;
    std::uint32_t channelFlowUnconvergedSubstepCount = 0U;
    std::uint32_t activeSubductionTrenchCellCount = 0U;
    std::uint32_t activeVolcanicArcCellCount = 0U;
    double arcFluxFiftyPercentAreaFraction = 0.0;
    double arcFluxNinetyPercentAreaFraction = 0.0;
    std::vector<double> columnColdSlabThermalDeficitJoules;
    std::vector<ColumnRecycledCrustMass> columnRecycledRootMasses;
    std::vector<ColumnRecycledCrustMass> columnSubductionRecycledMasses;
    std::vector<double> columnRidgeAccretedBasaltMassKilograms;
    std::vector<ColumnRecycledCrustMass> columnImpactorAccretedMasses;
    std::vector<double> columnImpactShockThermalEnergyJoules;
    double peakSurfaceReliefMeters = 0.0;
    double meanImpactFluencePerSquareKilometer = 0.0;
    std::uint32_t survivingMacroCraterCount = 0U;
    std::uint32_t newlyBakedBasinCount = 0U;
    std::uint32_t stepBolideCount = 0U;
    double stepImpactorAccretedMassKilograms = 0.0;
    double stepImpactorDeliveredKineticEnergyJoules = 0.0;
    double stepImpactorShockThermalEnergyJoules = 0.0;
    double stepImpactMeltVolumeCubicMeters = 0.0;
    double finalNonlinearResidual = 0.0;
    std::uint32_t picardIterationsCompleted = 0U;
    std::uint32_t totalLinearSolverIterations = 0U;
    std::uint32_t preconditionerRebuildCount = 0U;
    std::uint32_t nonPositivePreconditionerEventCount = 0U;
    bool solverConverged = false;
    bool solverFailed = false;
};

} // namespace derivean::simulation::crustalSurface
