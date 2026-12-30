#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/FastErrorFunction.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnThermal {
namespace {

// Per-column adaptive sub-integration strictly for columns traversing the turbulent-to-solid rheological lock-up
// transition (or large molten cooling swings) on long global steps. Resolves the rapid turbulent quench in small
// midpoint-polished slices while advancing the solid-conduction tail in one implicit step, preserving exact per-column
// energy closure and 1T == NT bitwise determinism without imposing global thermal substeps on solid columns.
[[nodiscard]] ImplicitTwoNodeResult solveAdaptiveImplicitTwoNodeTransient(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialMantleTemperatureKelvin,
    double initialMantleLiquidFraction, double initialCrustTemperatureKelvin, double startCrustMobility,
    double startMantleMobility, const ImplicitTwoNodeParameters& parameters,
    detail::PreparedImplicitTwoNodeContext& contextInOut) noexcept {
    constexpr double maximumSubstepMobilityChange = 0.04;
    constexpr double maximumSubstepCrustTemperatureChangeKelvin = 80.0;
    constexpr double minimumAdaptiveSubstepSeconds = 1.0;
    constexpr std::uint32_t maximumAdaptiveSubsteps = 96U;
    constexpr std::uint32_t maximumStepShrinkAttempts = 12U;

    const double greenhouseBlanketingRatio =
        std::clamp(parameters.emissivity / std::max(contextInOut.effectiveEmissivity, 1.0e-4), 1.0, 1000.0);
    const double initialFluidSubstepSeconds = 5.0 * chronology::secondsPerJulianYear * greenhouseBlanketingRatio;
    const double totalSolarEnergyJoules =
        parameters.absorbedSolarFluxWattsPerSquareMeter * parameters.areaSquareMeters * parameters.durationSeconds;
    const double totalLateralHeatEnergyJoules =
        parameters.lateralHeatFluxWattsPerSquareMeter * parameters.areaSquareMeters * parameters.durationSeconds;

    double currentMantleEnergyJoules = initialMantleEnergyJoules;
    double currentCrustEnergyJoules = initialCrustEnergyJoules;
    double currentMantleTemperatureKelvin = initialMantleTemperatureKelvin;
    double currentMantleLiquidFraction = initialMantleLiquidFraction;
    double currentCrustTemperatureKelvin = initialCrustTemperatureKelvin;
    double currentCrustMobility = startCrustMobility;
    double currentMantleMobility = startMantleMobility;
    double currentSkinTemperatureGuessKelvin = parameters.initialSkinTemperatureGuessKelvin;
    double remainingDurationSeconds = parameters.durationSeconds;
    double remainingMantleRadiogenicJoules = parameters.mantleRadiogenicEnergyJoules;
    double remainingCrustRadiogenicJoules = parameters.crustRadiogenicEnergyJoules;
    double candidateStepSeconds = (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
                                      ? std::min(remainingDurationSeconds, initialFluidSubstepSeconds)
                                      : remainingDurationSeconds;

    world::CompensatedSum elapsedDurationSum{};
    world::CompensatedSum radiatedEnergySum{};
    world::CompensatedSum solarEnergySum{};
    world::CompensatedSum lateralHeatEnergySum{};
    world::CompensatedSum coreHeatExtractedSum{};
    world::CompensatedSum mantleToCrustEnergySum{};
    ImplicitTwoNodeResult lastAcceptedResult{};

    for (std::uint32_t substepIndex = 0U; substepIndex < maximumAdaptiveSubsteps && remainingDurationSeconds > 0.0;
         ++substepIndex) {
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
            substepParameters.initialSkinTemperatureGuessKelvin = currentSkinTemperatureGuessKelvin;
            if (takesEntireRemainder && parameters.areaSquareMeters > 0.0 && stepDurationSeconds > 0.0) {
                // Close exact solar and zero-sum lateral heat energy across all adaptive slices to machine precision.
                const double inverseAreaDuration = 1.0 / (parameters.areaSquareMeters * stepDurationSeconds);
                substepParameters.absorbedSolarFluxWattsPerSquareMeter =
                    (totalSolarEnergyJoules - world::combined(solarEnergySum)) * inverseAreaDuration;
                substepParameters.lateralHeatFluxWattsPerSquareMeter =
                    (totalLateralHeatEnergyJoules - world::combined(lateralHeatEnergySum)) * inverseAreaDuration;
            }

            ImplicitTwoNodeResult trialResult = detail::solveImplicitTwoNodeFixedMobilityPrepared(
                currentMantleEnergyJoules, currentCrustEnergyJoules, currentMantleTemperatureKelvin,
                currentCrustTemperatureKelvin, currentCrustMobility, currentMantleMobility,
                currentCrustTemperatureKelvin, currentMantleTemperatureKelvin, currentCrustTemperatureKelvin,
                substepParameters, contextInOut);
            const double trialEndCrustMobility =
                detail::evaluateFastColumnSmoothMeltMobility(trialResult.liquidFraction);
            const bool crossesTurbulentTransition =
                std::max(currentCrustMobility, trialEndCrustMobility) > minimumTurbulentMagmaConvectionMobility;
            const bool needsShrink =
                !isFinalBudgetStep && attempt < maximumStepShrinkAttempts && crossesTurbulentTransition &&
                stepDurationSeconds > minimumAdaptiveSubstepSeconds &&
                (std::abs(trialEndCrustMobility - currentCrustMobility) > maximumSubstepMobilityChange ||
                 std::abs(trialResult.crustTemperatureKelvin - currentCrustTemperatureKelvin) >
                     maximumSubstepCrustTemperatureChangeKelvin);
            if (needsShrink) {
                const double shrinkFactor =
                    (currentCrustMobility > minimumTurbulentMagmaConvectionMobility) ? 0.25 : 0.5;
                candidateStepSeconds = std::max(minimumAdaptiveSubstepSeconds, shrinkFactor * stepDurationSeconds);
                continue;
            }

            if (crossesTurbulentTransition) {
                acceptedResult = detail::solveMidpointPolishedThermalSubstep(
                    currentMantleEnergyJoules, currentCrustEnergyJoules, currentCrustMobility, currentMantleMobility,
                    currentMantleLiquidFraction, currentCrustTemperatureKelvin, currentMantleTemperatureKelvin,
                    trialResult, trialEndCrustMobility, substepParameters, contextInOut);
            } else {
                trialResult.endMeltMobility = trialEndCrustMobility;
                trialResult.endMantleMobility = 0.0;
                acceptedResult = trialResult;
            }
            break;
        }

        world::accumulate(radiatedEnergySum, acceptedResult.radiatedEnergyJoules);
        world::accumulate(solarEnergySum, acceptedResult.solarEnergyJoules);
        world::accumulate(lateralHeatEnergySum, acceptedResult.lateralHeatEnergyJoules);
        world::accumulate(coreHeatExtractedSum, acceptedResult.coreHeatExtractedJoules);
        world::accumulate(mantleToCrustEnergySum, acceptedResult.mantleToCrustEnergyJoules);

        const double previousCrustMobility = currentCrustMobility;
        const double previousCrustTemperature = currentCrustTemperatureKelvin;
        currentMantleEnergyJoules = acceptedResult.mantleEnergyJoules;
        currentCrustEnergyJoules = acceptedResult.crustEnergyJoules;
        currentMantleTemperatureKelvin = acceptedResult.mantleTemperatureKelvin;
        currentMantleLiquidFraction = acceptedResult.endMantleLiquidFraction;
        currentCrustTemperatureKelvin = acceptedResult.crustTemperatureKelvin;
        currentCrustMobility = acceptedResult.endMeltMobility;
        currentMantleMobility = acceptedResult.endMantleMobility;
        currentSkinTemperatureGuessKelvin = acceptedResult.skinTemperatureKelvin;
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
            if (currentCrustMobility <= minimumTurbulentMagmaConvectionMobility) {
                candidateStepSeconds = remainingDurationSeconds;
            } else {
                const double acceptedMobilityDelta = std::abs(currentCrustMobility - previousCrustMobility);
                const double acceptedTemperatureDelta =
                    std::abs(currentCrustTemperatureKelvin - previousCrustTemperature);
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

    const double startCrustMobility = detail::evaluateFastColumnSmoothMeltMobility(initialLiquidFraction);
    detail::PreparedImplicitTwoNodeContext context =
        detail::prepareImplicitTwoNodeContext(parameters, startCrustMobility > minimumTurbulentMagmaConvectionMobility);
    const auto startMantleState =
        parameters.mantleMassKilograms > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / parameters.mantleMassKilograms)
            : planetColumns::MantleThermalState{referenceConvectingMantleTemperatureKelvin, 0.0};
    const double startCrustTemperature =
        parameters.crustMassKilograms > 0.0
            ? planetColumns::invertCrustSpecificEnthalpyWithProperties(
                  initialCrustEnergyJoules / parameters.crustMassKilograms, context.crustPhase)
                  .temperatureKelvin
            : startMantleState.temperatureKelvin;
    const double startMantleMobility =
        (startCrustMobility > minimumTurbulentMagmaConvectionMobility)
            ? detail::evaluateFastColumnSmoothMeltMobility(startMantleState.liquidFraction)
            : 0.0;

    ImplicitTwoNodeResult solved = detail::solveImplicitTwoNodeFixedMobilityPrepared(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startMantleState.temperatureKelvin, startCrustTemperature,
        startCrustMobility, startMantleMobility, startCrustTemperature, startMantleState.temperatureKelvin,
        startCrustTemperature, parameters, context);
    const double endCrustMobility = detail::evaluateFastColumnSmoothMeltMobility(solved.liquidFraction);
    if (std::max(startCrustMobility, endCrustMobility) > minimumTurbulentMagmaConvectionMobility) {
        const double mobilityDelta = std::abs(endCrustMobility - startCrustMobility);
        const double crustTemperatureDelta = std::abs(solved.crustTemperatureKelvin - startCrustTemperature);
        if (parameters.durationSeconds > 1.0 && (mobilityDelta > adaptiveTransientMobilityDeltaThreshold ||
                                                 crustTemperatureDelta > adaptiveTransientTemperatureDeltaKelvin)) {
            return solveAdaptiveImplicitTwoNodeTransient(initialMantleEnergyJoules, initialCrustEnergyJoules,
                                                         startMantleState.temperatureKelvin,
                                                         startMantleState.liquidFraction, startCrustTemperature,
                                                         startCrustMobility, startMantleMobility, parameters, context);
        }
        return detail::solveMidpointPolishedThermalSubstep(
            initialMantleEnergyJoules, initialCrustEnergyJoules, startCrustMobility, startMantleMobility,
            startMantleState.liquidFraction, startCrustTemperature, startMantleState.temperatureKelvin, solved,
            endCrustMobility, parameters, context);
    }
    solved.endMeltMobility = endCrustMobility;
    return solved;
}

} // namespace derivean::simulation::columnThermal
