#pragma once

#include <cstdint>

namespace derivean::simulation::mantleConvection {

struct MantleConvectionLedger {
    double viscousDissipationEnergyJoules = 0.0;
    double adiabaticAdvectionWorkJoules = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double balanceResidualJoules = 0.0;
    double convectiveHeatTransportWatts = 0.0;
    double maximumConvectiveVelocityMetersPerSecond = 0.0;
    double meanUpperMantleVelocityMetersPerSecond = 0.0;
    double maximumDivergenceRelativeResidual = 0.0;
    double maximumSpeciesMassRelativeError = 0.0;
    double realizedVelocityScaleFactor = 1.0;
    double clippedMassTransferKilograms = 0.0;
    std::uint64_t viscosityBelowFloorCellCount = 0U;
    std::uint64_t viscosityInteriorCellCount = 0U;
    std::uint64_t viscosityAboveCeilingCellCount = 0U;
    std::uint32_t advectionSubstepCount = 0U;
    std::uint32_t pressureSolverIterations = 0U;
    bool massTransferred = false;
};

} // namespace derivean::simulation::mantleConvection
