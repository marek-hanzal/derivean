#pragma once

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

struct TectonicsLedger {
    double totalSpeciesMassRelativeError = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double viscousDissipationEnergyJoules = 0.0;
    double pressureVolumeWorkJoules = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double balanceResidualJoules = 0.0;
    double convectiveHeatTransportWatts = 0.0;
    double eruptedVolcanicMassKilograms = 0.0;
    double emergedSurfaceFluidVolumeCubicMeters = 0.0;
    double netVolcanicRadialVolumeDeltaCubicMeters = 0.0;
    double emplacedSurfaceFluidVolumeCubicMeters = 0.0;
    double surfaceFluidVolumeConservationRelativeError = 0.0;
    double exsolvedVolatileVolumeCubicMeters = 0.0;
    double condensedVolatileVolumeCubicMeters = 0.0;
    double petrologicDifferentiatedMassKilograms = 0.0;
    double petrologicMetamorphosedMassKilograms = 0.0;
    double crustalPlatenessMetric = 0.0;
    double crustalRigidInteriorAreaFraction = 0.0;
    double peakMountainToRiftReliefMeters = 0.0;
    double maximumConvectiveVelocityMetersPerSecond = 0.0;
    double maximumDivergenceRelativeResidual = 0.0;
    double clippedConvectionMassKilograms = 0.0;
    double clippedCrustalVolumeCubicMeters = 0.0;
    double clippedVolcanicVolumeCubicMeters = 0.0;
    std::uint64_t viscosityBelowFloorCellCount = 0U;
    std::uint64_t viscosityInteriorCellCount = 0U;
    std::uint64_t viscosityAboveCeilingCellCount = 0U;
    std::uint64_t hydrostaticPressureClampCount = 0U;
    std::uint64_t hydrostaticGravityClampCount = 0U;
    std::uint32_t activeFaultColumnCount = 0U;
    std::uint32_t activeThrustFaultColumnCount = 0U;
    std::uint32_t activeNormalFaultColumnCount = 0U;
    std::uint32_t activeStrikeSlipFaultColumnCount = 0U;
    std::uint32_t activeVolcanicColumnCount = 0U;
    std::uint32_t convectionSubstepCount = 0U;
    std::uint32_t crustalDeformationSubstepCount = 0U;
    std::uint32_t pressureSolverIterations = 0U;
    // Explicit separate spatial-grid relief diagnostics (never mixed via std::max across incompatible grids).
    double coarseSurfaceReliefMeters = 0.0;
    double crustalSurfaceReliefMeters = 0.0;
    // Explicit volatile balance remainder in 2D L_surface projection (exsolved = condensed + uncondensed).
    double uncondensedVolatileVolumeCubicMeters = 0.0;
    // Explicit 2D L_surface crustal stratigraphy root-removal diagnostics (authoritative 3D mantle mass is conserved
    // independently in MaterialFields without double-counting).
    double delaminatedCrustVolumeCubicMeters = 0.0;
    double delaminatedCrustMassKilograms = 0.0;
    double thermallyAblatedCrustVolumeCubicMeters = 0.0;
    double thermallyAblatedCrustMassKilograms = 0.0;
    // Explicit CEB-26 external bolide accretion mass & shock thermal energy ingress into 3D MaterialFields
    // (0.0 whenever crustal impacts are disabled or zero bolides hit).
    double externalImpactorMassKilograms = 0.0;
    double externalImpactorMetallicMassKilograms = 0.0;
    double externalImpactorSilicateMassKilograms = 0.0;
    double externalImpactorVolatileMassKilograms = 0.0;
    double externalImpactorHydrousMassKilograms = 0.0;
    double externalImpactThermalEnergyJoules = 0.0;

    bool operator==(const TectonicsLedger&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
