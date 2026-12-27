// Cohesive 2-node mantle-crust implicit thermal solver with midpoint polish and adaptive melt-lockup sub-integration
// (256 lines).
#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnThermal {
namespace {

[[nodiscard]] ImplicitTwoNodeResult solveMidpointPolishedSubstep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double startCrustMobility,
    double startMantleMobility, double startCrustTemperatureKelvin, double startMantleTemperatureKelvin,
    const ImplicitTwoNodeResult& trialResult, double trialEndCrustMobility,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    const double resolvedStartMantleMobility =
        (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
            ? startMantleMobility
            : smoothMeltMobilityFactor(parameters.mantleMassKilograms > 0.0
                                           ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules /
                                                                                         parameters.mantleMassKilograms)
                                                 .liquidFraction
                                           : 0.0);
    const double endMantleMobility = smoothMeltMobilityFactor(trialResult.endMantleLiquidFraction);
    const double midpointCrustMobility = 0.5 * (startCrustMobility + trialEndCrustMobility);
    const double midpointMantleMobility = 0.5 * (resolvedStartMantleMobility + endMantleMobility);
    const double midpointCrustTemperature = 0.5 * (startCrustTemperatureKelvin + trialResult.crustTemperatureKelvin);
    const double midpointMantleTemperature = 0.5 * (startMantleTemperatureKelvin + trialResult.mantleTemperatureKelvin);
    ImplicitTwoNodeResult polished = detail::solveImplicitTwoNodeFixedMobility(
        initialMantleEnergyJoules, initialCrustEnergyJoules, midpointCrustMobility, midpointMantleMobility,
        midpointCrustTemperature, midpointMantleTemperature, parameters);
    polished.endMeltMobility = smoothMeltMobilityFactor(polished.liquidFraction);
    return polished;
}

// Per-column adaptive sub-integration strictly for columns traversing the turbulent-to-solid rheological lock-up
// transition (or large molten cooling swings) on long global steps. Resolves the rapid turbulent quench in small
// midpoint-polished slices while advancing the solid-conduction tail in one implicit step, preserving exact per-column
// energy closure and 1T == NT bitwise determinism without imposing global thermal substeps on solid columns.
[[nodiscard]] ImplicitTwoNodeResult solveAdaptiveImplicitTwoNodeTransient(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialLiquidFraction,
    double startCrustMobility, const planetColumns::CrustPhaseProperties& phase,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double maximumSubstepMobilityChange = 0.04;
    constexpr double maximumSubstepCrustTemperatureChangeKelvin = 80.0;
    constexpr double minimumAdaptiveSubstepSeconds = 1.0;
    constexpr std::uint32_t maximumAdaptiveSubsteps = 96U;
    constexpr std::uint32_t maximumStepShrinkAttempts = 12U;

    const double effectiveEmissivity =
        parameters.effectiveRadiativeEmissivity > 0.0 ? parameters.effectiveRadiativeEmissivity : parameters.emissivity;
    const double greenhouseBlanketingRatio =
        std::clamp(parameters.emissivity / std::max(effectiveEmissivity, 1.0e-4), 1.0, 1000.0);
    const double initialFluidSubstepSeconds = 5.0 * chronology::secondsPerJulianYear * greenhouseBlanketingRatio;

    double currentMantleEnergyJoules = initialMantleEnergyJoules;
    double currentCrustEnergyJoules = initialCrustEnergyJoules;
    double currentLiquidFraction = initialLiquidFraction;
    world::CompensatedSum elapsedDurationSum{};
    double remainingDurationSeconds = parameters.durationSeconds;
    double remainingMantleRadiogenicJoules = parameters.mantleRadiogenicEnergyJoules;
    double remainingCrustRadiogenicJoules = parameters.crustRadiogenicEnergyJoules;
    const double totalSolarEnergyJoules =
        parameters.absorbedSolarFluxWattsPerSquareMeter * parameters.areaSquareMeters * parameters.durationSeconds;
    const double totalLateralHeatEnergyJoules =
        parameters.lateralHeatFluxWattsPerSquareMeter * parameters.areaSquareMeters * parameters.durationSeconds;
    double candidateStepSeconds = (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                      ? std::min(remainingDurationSeconds, initialFluidSubstepSeconds)
                                      : remainingDurationSeconds;

    world::CompensatedSum radiatedEnergySum{};
    world::CompensatedSum solarEnergySum{};
    world::CompensatedSum lateralHeatEnergySum{};
    world::CompensatedSum coreHeatExtractedSum{};
    world::CompensatedSum mantleToCrustEnergySum{};
    ImplicitTwoNodeResult lastAcceptedResult{};

    for (std::uint32_t substepIndex = 0U; substepIndex < maximumAdaptiveSubsteps && remainingDurationSeconds > 0.0;
         ++substepIndex) {
        const auto currentMantleState =
            parameters.mantleMassKilograms > 0.0
                ? planetColumns::invertMantleSpecificEnthalpy(currentMantleEnergyJoules /
                                                              parameters.mantleMassKilograms)
                : planetColumns::MantleThermalState{referenceConvectingMantleTemperatureKelvin, 0.0};
        const double currentCrustTemperature =
            parameters.crustMassKilograms > 0.0 ? planetColumns::invertCrustSpecificEnthalpyWithProperties(
                                                      currentCrustEnergyJoules / parameters.crustMassKilograms, phase)
                                                      .temperatureKelvin
                                                : currentMantleState.temperatureKelvin;
        const double currentCrustMobility = smoothMeltMobilityFactor(currentLiquidFraction);
        const double currentMantleMobility = (currentCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                                 ? smoothMeltMobilityFactor(currentMantleState.liquidFraction)
                                                 : 0.0;
        const bool isFinalBudgetStep = (substepIndex + 1U == maximumAdaptiveSubsteps);

        bool takesEntireRemainder = false;
        double stepDurationSeconds = 0.0;
        double stepMantleRadiogenicJoules = 0.0;
        double stepCrustRadiogenicJoules = 0.0;
        ImplicitTwoNodeResult acceptedResult{};

        for (std::uint32_t attempt = 0U; attempt <= maximumStepShrinkAttempts; ++attempt) {
            takesEntireRemainder = isFinalBudgetStep || (remainingDurationSeconds <= 1.5 * candidateStepSeconds);
            stepDurationSeconds = takesEntireRemainder ? remainingDurationSeconds : candidateStepSeconds;
            if (takesEntireRemainder) {
                stepMantleRadiogenicJoules = remainingMantleRadiogenicJoules;
                stepCrustRadiogenicJoules = remainingCrustRadiogenicJoules;
            } else {
                const double durationFraction = stepDurationSeconds / remainingDurationSeconds;
                stepMantleRadiogenicJoules = remainingMantleRadiogenicJoules * durationFraction;
                stepCrustRadiogenicJoules = remainingCrustRadiogenicJoules * durationFraction;
            }

            ImplicitTwoNodeParameters substepParameters = parameters;
            substepParameters.durationSeconds = stepDurationSeconds;
            substepParameters.mantleRadiogenicEnergyJoules = stepMantleRadiogenicJoules;
            substepParameters.crustRadiogenicEnergyJoules = stepCrustRadiogenicJoules;
            if (takesEntireRemainder && parameters.areaSquareMeters > 0.0 && stepDurationSeconds > 0.0) {
                // Close exact solar and zero-sum lateral heat energy across all adaptive slices to machine precision.
                const double inverseAreaDuration = 1.0 / (parameters.areaSquareMeters * stepDurationSeconds);
                substepParameters.absorbedSolarFluxWattsPerSquareMeter =
                    (totalSolarEnergyJoules - world::combined(solarEnergySum)) * inverseAreaDuration;
                substepParameters.lateralHeatFluxWattsPerSquareMeter =
                    (totalLateralHeatEnergyJoules - world::combined(lateralHeatEnergySum)) * inverseAreaDuration;
            }

            ImplicitTwoNodeResult trialResult = detail::solveImplicitTwoNodeFixedMobility(
                currentMantleEnergyJoules, currentCrustEnergyJoules, currentCrustMobility, currentMantleMobility,
                currentCrustTemperature, currentMantleState.temperatureKelvin, substepParameters);
            const double trialEndCrustMobility = smoothMeltMobilityFactor(trialResult.liquidFraction);
            const bool crossesTurbulentTransition =
                std::max(currentCrustMobility, trialEndCrustMobility) > minimumTurbulentMagmaConvectionMobility;
            const double trialMobilityDelta = std::abs(trialEndCrustMobility - currentCrustMobility);
            const double trialCrustTemperatureDelta =
                std::abs(trialResult.crustTemperatureKelvin - currentCrustTemperature);
            const bool needsShrink = !isFinalBudgetStep && attempt < maximumStepShrinkAttempts &&
                                     crossesTurbulentTransition &&
                                     stepDurationSeconds > minimumAdaptiveSubstepSeconds &&
                                     (trialMobilityDelta > maximumSubstepMobilityChange ||
                                      trialCrustTemperatureDelta > maximumSubstepCrustTemperatureChangeKelvin);
            if (needsShrink) {
                const double shrinkFactor =
                    (currentCrustMobility > minimumTurbulentMagmaConvectionMobility) ? 0.25 : 0.5;
                candidateStepSeconds = std::max(minimumAdaptiveSubstepSeconds, shrinkFactor * stepDurationSeconds);
                continue;
            }

            if (crossesTurbulentTransition) {
                acceptedResult = solveMidpointPolishedSubstep(
                    currentMantleEnergyJoules, currentCrustEnergyJoules, currentCrustMobility, currentMantleMobility,
                    currentCrustTemperature, currentMantleState.temperatureKelvin, trialResult, trialEndCrustMobility,
                    substepParameters);
            } else {
                trialResult.endMeltMobility = trialEndCrustMobility;
                acceptedResult = trialResult;
            }
            break;
        }

        world::accumulate(radiatedEnergySum, acceptedResult.radiatedEnergyJoules);
        world::accumulate(solarEnergySum, acceptedResult.solarEnergyJoules);
        world::accumulate(lateralHeatEnergySum, acceptedResult.lateralHeatEnergyJoules);
        world::accumulate(coreHeatExtractedSum, acceptedResult.coreHeatExtractedJoules);
        world::accumulate(mantleToCrustEnergySum, acceptedResult.mantleToCrustEnergyJoules);

        currentMantleEnergyJoules = acceptedResult.mantleEnergyJoules;
        currentCrustEnergyJoules = acceptedResult.crustEnergyJoules;
        currentLiquidFraction = acceptedResult.liquidFraction;
        if (takesEntireRemainder) {
            remainingDurationSeconds = 0.0;
            remainingMantleRadiogenicJoules = 0.0;
            remainingCrustRadiogenicJoules = 0.0;
        } else {
            world::accumulate(elapsedDurationSum, stepDurationSeconds);
            remainingDurationSeconds = std::max(0.0, parameters.durationSeconds - world::combined(elapsedDurationSum));
            remainingMantleRadiogenicJoules -= stepMantleRadiogenicJoules;
            remainingCrustRadiogenicJoules -= stepCrustRadiogenicJoules;
        }
        lastAcceptedResult = acceptedResult;

        if (remainingDurationSeconds > 0.0) {
            const double acceptedEndMobility = acceptedResult.endMeltMobility;
            if (acceptedEndMobility <= minimumTurbulentMagmaConvectionMobility) {
                // Below percolation threshold solid conduction is constant; attempt the entire solid tail in one step.
                candidateStepSeconds = remainingDurationSeconds;
            } else {
                const double acceptedMobilityDelta = std::abs(acceptedEndMobility - currentCrustMobility);
                const double acceptedTemperatureDelta =
                    std::abs(acceptedResult.crustTemperatureKelvin - currentCrustTemperature);
                const double growthFactor =
                    (acceptedMobilityDelta < 0.015 && acceptedTemperatureDelta < 25.0) ? 2.0 : 1.35;
                candidateStepSeconds = std::min(remainingDurationSeconds, stepDurationSeconds * growthFactor);
            }
        }
    }

    lastAcceptedResult.radiatedEnergyJoules = world::combined(radiatedEnergySum);
    lastAcceptedResult.solarEnergyJoules = world::combined(solarEnergySum);
    lastAcceptedResult.lateralHeatEnergyJoules = world::combined(lateralHeatEnergySum);
    lastAcceptedResult.coreHeatExtractedJoules = world::combined(coreHeatExtractedSum);
    lastAcceptedResult.mantleToCrustEnergyJoules = world::combined(mantleToCrustEnergySum);
    return lastAcceptedResult;
}

} // namespace

ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(double initialMantleEnergyJoules, double initialCrustEnergyJoules,
                                                      double initialLiquidFraction,
                                                      const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double adaptiveTransientMobilityDeltaThreshold = 0.03;
    constexpr double adaptiveTransientTemperatureDeltaKelvin = 80.0;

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
        const double mobilityDelta = std::abs(endCrustMobility - startCrustMobility);
        const double crustTemperatureDelta = std::abs(solved.crustTemperatureKelvin - startCrustTemperature);
        if (parameters.durationSeconds > 1.0 && (mobilityDelta > adaptiveTransientMobilityDeltaThreshold ||
                                                 crustTemperatureDelta > adaptiveTransientTemperatureDeltaKelvin)) {
            return solveAdaptiveImplicitTwoNodeTransient(initialMantleEnergyJoules, initialCrustEnergyJoules,
                                                         initialLiquidFraction, startCrustMobility, phase, parameters);
        }
        // Small smooth turbulent steps stay accurately resolved with a single midpoint Picard re-solve.
        return solveMidpointPolishedSubstep(initialMantleEnergyJoules, initialCrustEnergyJoules, startCrustMobility,
                                            startMantleMobility, startCrustTemperature,
                                            startMantleState.temperatureKelvin, solved, endCrustMobility, parameters);
    }
    solved.endMeltMobility = endCrustMobility;
    return solved;
}

} // namespace derivean::simulation::columnThermal
