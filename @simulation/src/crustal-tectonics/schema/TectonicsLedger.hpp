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
    double peakMountainToRiftReliefMeters = 0.0;
    double maximumConvectiveVelocityMetersPerSecond = 0.0;
    double maximumDivergenceRelativeResidual = 0.0;
    std::uint32_t activeFaultColumnCount = 0U;
    std::uint32_t activeThrustFaultColumnCount = 0U;
    std::uint32_t activeNormalFaultColumnCount = 0U;
    std::uint32_t activeStrikeSlipFaultColumnCount = 0U;
    std::uint32_t activeVolcanicColumnCount = 0U;
    std::uint32_t convectionSubstepCount = 0U;
    std::uint32_t pressureSolverIterations = 0U;
};

} // namespace derivean::simulation::crustalTectonics
