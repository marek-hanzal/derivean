#pragma once

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Complete energy balance accounting across one committed planetary thermal evolution step.
struct ThermalEnergyLedger {
    double initialTotalInternalEnergyJoules = 0.0;
    double finalTotalInternalEnergyJoules = 0.0;
    double solarEnergyInputJoules = 0.0;
    double radiogenicEnergyInputJoules = 0.0;
    double tidalEnergyInputJoules = 0.0;
    double radiatedEnergyOutputJoules = 0.0;
    double internalConductionResidualJoules = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double algebraicFluxResidualJoules = 0.0;
    double balanceResidualJoules = 0.0;
    double meanSurfaceSkinTemperatureKelvin = 0.0;
    double equatorSurfaceSkinTemperatureKelvin = 0.0;
    double poleSurfaceSkinTemperatureKelvin = 0.0;
    double meanSurfaceConductiveHeatFluxWattsPerSquareMeter = 0.0;
    std::uint32_t substepCount = 0U;
    std::uint32_t totalNewtonIterations = 0U;
    std::uint32_t totalLinearIterations = 0U;
};

} // namespace derivean::simulation::thermalEvolution
