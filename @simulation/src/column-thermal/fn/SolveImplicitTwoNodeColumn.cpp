#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal {

ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(double initialMantleEnergyJoules, double initialCrustEnergyJoules,
                                                      double initialLiquidFraction,
                                                      const ImplicitTwoNodeParameters& parameters) noexcept {
    const auto startMantleState =
        parameters.mantleMassKilograms > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / parameters.mantleMassKilograms)
            : planetColumns::MantleThermalState{referenceConvectingMantleTemperatureKelvin, 0.0};
    const auto phase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double startCrustTemperature = parameters.crustMassKilograms > 0.0
                                             ? planetColumns::invertCrustSpecificEnthalpyWithProperties(
                                                   initialCrustEnergyJoules / parameters.crustMassKilograms, phase)
                                                   .temperatureKelvin
                                             : startMantleState.temperatureKelvin;
    const double startCrustMobility = smoothMeltMobilityFactor(initialLiquidFraction);
    const double startMantleMobility = smoothMeltMobilityFactor(startMantleState.liquidFraction);

    ImplicitTwoNodeResult solved = detail::solveImplicitTwoNodeFixedMobility(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startCrustMobility, startMantleMobility,
        startCrustTemperature, startMantleState.temperatureKelvin, parameters);
    const double endCrustMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    const double endMantleMobility = smoothMeltMobilityFactor(solved.endMantleLiquidFraction);
    if (std::max(startCrustMobility, endCrustMobility) > 1.0e-12 ||
        std::abs(endCrustMobility - startCrustMobility) > 1.0e-12 ||
        std::abs(endMantleMobility - startMantleMobility) > 1.0e-12) {
        // Midpoint Picard re-solve eliminates explicit conductance overshoot across crust & mantle rheological lock-up
        // and turbulent viscosity/Rayleigh shifts.
        const double midpointCrustMobility = 0.5 * (startCrustMobility + endCrustMobility);
        const double midpointMantleMobility = 0.5 * (startMantleMobility + endMantleMobility);
        const double midpointCrustTemperature = 0.5 * (startCrustTemperature + solved.crustTemperatureKelvin);
        const double midpointMantleTemperature =
            0.5 * (startMantleState.temperatureKelvin + solved.mantleTemperatureKelvin);
        solved = detail::solveImplicitTwoNodeFixedMobility(
            initialMantleEnergyJoules, initialCrustEnergyJoules, midpointCrustMobility, midpointMantleMobility,
            midpointCrustTemperature, midpointMantleTemperature, parameters);
        solved.endMeltMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    } else {
        solved.endMeltMobility = endCrustMobility;
    }
    return solved;
}

} // namespace derivean::simulation::columnThermal
