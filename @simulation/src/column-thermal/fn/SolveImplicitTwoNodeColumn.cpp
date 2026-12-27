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
    const double startMantleMobility = (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                           ? smoothMeltMobilityFactor(startMantleState.liquidFraction)
                                           : 0.0;

    ImplicitTwoNodeResult solved = detail::solveImplicitTwoNodeFixedMobility(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startCrustMobility, startMantleMobility,
        startCrustTemperature, startMantleState.temperatureKelvin, parameters);
    const double endCrustMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    if (std::max(startCrustMobility, endCrustMobility) > minimumTurbulentMagmaConvectionMobility) {
        // Midpoint Picard re-solve eliminates explicit conductance overshoot across crust & mantle rheological lock-up
        // and turbulent viscosity/Rayleigh shifts. Below minimumTurbulentMagmaConvectionMobility both conductances are
        // strictly constant solid conduction so the initial implicit solve is already exact.
        const double resolvedStartMantleMobility = (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                                       ? startMantleMobility
                                                       : smoothMeltMobilityFactor(startMantleState.liquidFraction);
        const double endMantleMobility = smoothMeltMobilityFactor(solved.endMantleLiquidFraction);
        const double midpointCrustMobility = 0.5 * (startCrustMobility + endCrustMobility);
        const double midpointMantleMobility = 0.5 * (resolvedStartMantleMobility + endMantleMobility);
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
