#pragma once

#include <cstdint>

namespace derivean::simulation::mantleConvection {

struct MantleConvectionLedger {
    double viscousDissipationEnergyJoules = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double balanceResidualJoules = 0.0;
    double convectiveHeatTransportWatts = 0.0;
    double maximumConvectiveVelocityMetersPerSecond = 0.0;
    double meanUpperMantleVelocityMetersPerSecond = 0.0;
    double maximumDivergenceRelativeResidual = 0.0;
    double maximumSpeciesMassRelativeError = 0.0;
    std::uint32_t advectionSubstepCount = 0U;
    std::uint32_t pressureSolverIterations = 0U;
    bool massTransferred = false;
};

} // namespace derivean::simulation::mantleConvection
