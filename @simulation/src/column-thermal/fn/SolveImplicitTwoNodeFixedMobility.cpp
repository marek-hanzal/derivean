// Cohesive implicit two-node fixed-mobility Backward-Euler solver (288 lines): solves exact piecewise-linear crust
// and 3 GPa mantle enthalpy via direct depressed-quartic elimination with safeguarded Newton fallback and exact
// closure.
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/SolveImplicitTwoNodeDepressedQuartic.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal::detail {

ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobilityPrepared(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialMantleTemperatureKelvin,
    double initialCrustTemperatureKelvin, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double initialGuessCrustTemperatureKelvin, const ImplicitTwoNodeParameters& parameters,
    PreparedImplicitTwoNodeContext& contextInOut) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackgroundFourthPower =
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin *
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin;
    const double area = parameters.areaSquareMeters;
    const double duration = parameters.durationSeconds;
    const double areaDuration = area * duration;
    const double mantleMass = parameters.mantleMassKilograms;
    const double crustMass = parameters.crustMassKilograms;
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const auto& phase = contextInOut.crustPhase;
    const double meltingSpecificHeat = contextInOut.crustMeltingSpecificHeatJoulesPerKilogramKelvin;
    const double effectiveEmissivity = contextInOut.effectiveEmissivity;
    const double radiationFactor = effectiveEmissivity * stefanBoltzmann;
    const double fourRadiationFactor = 4.0 * radiationFactor;
    const double totalDownwellingFlux = parameters.absorbedSolarFluxWattsPerSquareMeter +
                                        parameters.lateralHeatFluxWattsPerSquareMeter +
                                        contextInOut.spaceFluxWattsPerSquareMeter;
    const double solarEnergyJoules = parameters.absorbedSolarFluxWattsPerSquareMeter * areaDuration;
    const double lateralHeatEnergyJoules = parameters.lateralHeatFluxWattsPerSquareMeter * areaDuration;

    const CoupledColumnConductances conductances = evaluateCoupledColumnThermalConductancesPrepared(
        parameters, contextInOut, crustMeltMobility, mantleMeltMobility, referenceCrustTemperatureKelvin,
        referenceMantleTemperatureKelvin, std::max(0.0, totalDownwellingFlux));
    const double surfaceConductance = conductances.surfaceConductanceWattsPerSquareMeterKelvin;
    const double mantleCrustConductancePerArea = conductances.mantleCrustConductanceWattsPerSquareMeterKelvin;

    const double lowerMantleAdiabatMultiplier = contextInOut.lowerMantleAdiabatMultiplier;
    const double coreConductanceTime = contextInOut.coreConductanceWattsPerKelvin * duration;
    const double mantleCrustConductanceTime = mantleCrustConductancePerArea * areaDuration;

    // Exact closed-form 3-segment piecewise-linear elimination of T_m(T_c) from Backward-Euler mantle energy balance
    // including 3 GPa peridotite fusion latent heat.
    const double mantleLinearCoupling = coreConductanceTime * lowerMantleAdiabatMultiplier + mantleCrustConductanceTime;
    const double mantleSolidDenominator =
        std::max(contextInOut.mantleSolidCapacityJoulesPerKelvin + mantleLinearCoupling, 1.0);
    const double mantleMeltingDenominator =
        std::max(contextInOut.mantleMeltingCapacityJoulesPerKelvin + mantleLinearCoupling, 1.0);
    const double inverseMantleSolidDenominator = 1.0 / mantleSolidDenominator;
    const double inverseMantleMeltingDenominator = 1.0 / mantleMeltingDenominator;
    const double mantleLatentEnergyTotal = contextInOut.mantleLatentEnergyTotalJoules;
    const double mantleSolidusRightHandThreshold = mantleSolidDenominator * mantlePhase.solidusTemperatureKelvin;
    const double mantleLiquidusRightHandThreshold =
        mantleSolidDenominator * mantlePhase.liquidusTemperatureKelvin + mantleLatentEnergyTotal;
    const double mantleRightHandBase = initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules +
                                       coreConductanceTime * parameters.coreTemperatureKelvin;
    const double crustEnergyFixedOffset = -initialCrustEnergyJoules - parameters.crustRadiogenicEnergyJoules -
                                          solarEnergyJoules - lateralHeatEnergyJoules;

    auto evaluateResidualAndDerivative =
        [&](double trialCrustTemperature, double skinGuessKelvin, double& skinTemperatureOutput,
            double& emittedEnergyOutput, double& mantleTemperatureOutput, double& derivativeOutput) noexcept -> double {
        const double trialCrustEnergy =
            crustMass * planetColumns::crustSpecificEnthalpyWithProperties(trialCrustTemperature, phase);
        const double crustCapacityAtTemperature =
            crustMass * ((trialCrustTemperature > phase.solidusTemperatureKelvin &&
                          trialCrustTemperature < phase.liquidusTemperatureKelvin)
                             ? meltingSpecificHeat
                             : phase.specificHeatJoulesPerKilogramKelvin);

        skinTemperatureOutput = solveSurfaceSkinTemperatureKelvin(
            trialCrustTemperature, surfaceConductance, totalDownwellingFlux, effectiveEmissivity, skinGuessKelvin);
        const double skinThirdPower = skinTemperatureOutput * skinTemperatureOutput * skinTemperatureOutput;
        const double skinFourthPower = skinThirdPower * skinTemperatureOutput;
        emittedEnergyOutput = radiationFactor * (skinFourthPower - cosmicBackgroundFourthPower) * areaDuration;

        const double linearizedRadiation = fourRadiationFactor * skinThirdPower;
        const double emittedDerivative = areaDuration * ((linearizedRadiation * surfaceConductance) /
                                                         std::max(linearizedRadiation + surfaceConductance, 1.0e-30));

        const double mantleRightHandSide = mantleRightHandBase + mantleCrustConductanceTime * trialCrustTemperature;
        double mantleTemperatureSlope = 0.0;
        if (mantleRightHandSide <= mantleSolidusRightHandThreshold) {
            mantleTemperatureOutput = mantleRightHandSide * inverseMantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime * inverseMantleSolidDenominator;
        } else if (mantleRightHandSide >= mantleLiquidusRightHandThreshold) {
            mantleTemperatureOutput = (mantleRightHandSide - mantleLatentEnergyTotal) * inverseMantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime * inverseMantleSolidDenominator;
        } else {
            mantleTemperatureOutput =
                mantlePhase.solidusTemperatureKelvin +
                (mantleRightHandSide - mantleSolidusRightHandThreshold) * inverseMantleMeltingDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime * inverseMantleMeltingDenominator;
        }
        const double mantleToCrustEnergy =
            mantleCrustConductanceTime * (mantleTemperatureOutput - trialCrustTemperature);
        const double mantleToCrustDerivative = -mantleCrustConductanceTime * (1.0 - mantleTemperatureSlope);

        derivativeOutput = crustCapacityAtTemperature + emittedDerivative - mantleToCrustDerivative;
        return trialCrustEnergy + crustEnergyFixedOffset + emittedEnergyOutput - mantleToCrustEnergy;
    };

    double lowTemperature = cosmicMicrowaveBackgroundTemperatureKelvin;
    double highTemperature = std::max({initialCrustTemperatureKelvin, initialMantleTemperatureKelvin,
                                       parameters.coreTemperatureKelvin, 3000.0}) +
                             500.0;
    double skinTemperature = parameters.initialSkinTemperatureGuessKelvin;
    double emittedEnergy = 0.0;
    double mantleTemperature = initialMantleTemperatureKelvin;
    double derivative = 1.0;

    double crustTemperature = std::clamp(initialGuessCrustTemperatureKelvin, lowTemperature, highTemperature);
    bool solvedDirectlyByQuartic = false;
    if (crustMass > 0.0 && surfaceConductance > 0.0 && areaDuration > 0.0) {
        const DepressedQuarticSegmentInputs quarticInputs{
            .initialCrustEnergyJoules = initialCrustEnergyJoules,
            .crustMassKilograms = crustMass,
            .crustMeltingSpecificHeatJoulesPerKilogramKelvin = meltingSpecificHeat,
            .radiationFactor = radiationFactor,
            .cosmicBackgroundFourthPower = cosmicBackgroundFourthPower,
            .areaDuration = areaDuration,
            .totalDownwellingFluxWattsPerSquareMeter = totalDownwellingFlux,
            .surfaceConductanceWattsPerSquareMeterKelvin = surfaceConductance,
            .mantleCrustConductanceTime = mantleCrustConductanceTime,
            .coreConductanceAdiabatTime = coreConductanceTime * lowerMantleAdiabatMultiplier,
            .mantleSolidCapacityJoulesPerKelvin = contextInOut.mantleSolidCapacityJoulesPerKelvin,
            .mantleMeltingCapacityJoulesPerKelvin = contextInOut.mantleMeltingCapacityJoulesPerKelvin,
            .inverseMantleSolidDenominator = inverseMantleSolidDenominator,
            .inverseMantleMeltingDenominator = inverseMantleMeltingDenominator,
            .mantleLatentEnergyTotalJoules = mantleLatentEnergyTotal,
            .mantleSolidusRightHandThreshold = mantleSolidusRightHandThreshold,
            .mantleLiquidusRightHandThreshold = mantleLiquidusRightHandThreshold,
            .mantleRightHandBase = mantleRightHandBase,
            .crustRadiogenicEnergyJoules = parameters.crustRadiogenicEnergyJoules,
            .initialSkinTemperatureGuessKelvin = parameters.initialSkinTemperatureGuessKelvin,
            .crustPhase = phase,
            .mantlePhase = mantlePhase,
        };
        const std::uint8_t guessCrustSegment = classifyCrustEnthalpySegment(crustTemperature, phase);
        const std::uint8_t guessMantleSegment =
            classifyMantleEnthalpySegment(mantleRightHandBase + mantleCrustConductanceTime * crustTemperature,
                                          mantleSolidusRightHandThreshold, mantleLiquidusRightHandThreshold);
        DepressedQuarticTwoNodeSolution quarticSolution{};
        std::uint8_t nextCrustSegment = guessCrustSegment;
        std::uint8_t nextMantleSegment = guessMantleSegment;
        solvedDirectlyByQuartic = trySolveDepressedQuarticSegment(quarticInputs, guessCrustSegment, guessMantleSegment,
                                                                  quarticSolution, nextCrustSegment, nextMantleSegment);
        if (!solvedDirectlyByQuartic &&
            (nextCrustSegment != guessCrustSegment || nextMantleSegment != guessMantleSegment)) {
            std::uint8_t secondCrustSegment = nextCrustSegment;
            std::uint8_t secondMantleSegment = nextMantleSegment;
            solvedDirectlyByQuartic =
                trySolveDepressedQuarticSegment(quarticInputs, nextCrustSegment, nextMantleSegment, quarticSolution,
                                                secondCrustSegment, secondMantleSegment);
        }
        if (solvedDirectlyByQuartic) {
            crustTemperature = quarticSolution.crustTemperatureKelvin;
            skinTemperature = quarticSolution.skinTemperatureKelvin;
            mantleTemperature = quarticSolution.mantleTemperatureKelvin;
            emittedEnergy = quarticSolution.emittedEnergyJoules;
        }
    }

    if (!solvedDirectlyByQuartic) {
        const double energyScale = std::max({initialCrustEnergyJoules, initialMantleEnergyJoules * 1.0e-4, 1.0});
        bool evaluatedAtCurrentTemperature = false;
        bool highBoundVerified = false;
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double residual = evaluateResidualAndDerivative(crustTemperature, skinTemperature, skinTemperature,
                                                                  emittedEnergy, mantleTemperature, derivative);
            evaluatedAtCurrentTemperature = true;
            if (residual < 0.0) {
                lowTemperature = crustTemperature;
                if (!highBoundVerified) {
                    double boundSkinTemperature = 0.0;
                    double boundEmittedEnergy = 0.0;
                    double boundMantleTemperature = 0.0;
                    double boundDerivative = 1.0;
                    while (evaluateResidualAndDerivative(highTemperature, boundSkinTemperature, boundSkinTemperature,
                                                         boundEmittedEnergy, boundMantleTemperature,
                                                         boundDerivative) < 0.0 &&
                           highTemperature < 1.0e5) {
                        highTemperature *= 2.0;
                    }
                    highBoundVerified = true;
                }
            } else {
                highTemperature = crustTemperature;
                highBoundVerified = true;
            }
            if (std::abs(residual) <= 1.0e-13 * energyScale ||
                (highTemperature - lowTemperature) <= 1.0e-12 * std::max(1.0, crustTemperature)) {
                break;
            }
            double candidate = crustTemperature;
            if (derivative > 0.0) {
                const double step = residual / derivative;
                if (std::abs(step) <= 1.0e-12 * std::max(1.0, crustTemperature)) {
                    break;
                }
                candidate = crustTemperature - step;
            }
            if (!(candidate > lowTemperature && candidate < highTemperature)) {
                candidate = 0.5 * (lowTemperature + highTemperature);
            }
            crustTemperature = candidate;
            evaluatedAtCurrentTemperature = false;
        }

        if (!evaluatedAtCurrentTemperature) {
            (void)evaluateResidualAndDerivative(crustTemperature, skinTemperature, skinTemperature, emittedEnergy,
                                                mantleTemperature, derivative);
        }
    }
    const double coreHeatExtracted =
        coreConductanceTime * (parameters.coreTemperatureKelvin - lowerMantleAdiabatMultiplier * mantleTemperature);
    // Compute finalCrustEnergy directly from the converged implicit root to prevent catastrophic cancellation between
    // O(1e29 J) radiative/conductive fluxes when a stretched ridge column has very thin crust mass, then close
    // mantleToCrustEnergy algebraically from the exact crust balance so total energy is conserved to machine precision.
    const double finalCrustEnergy =
        crustMass > 0.0 ? crustMass * planetColumns::crustSpecificEnthalpyWithProperties(crustTemperature, phase) : 0.0;
    const double mantleToCrustEnergy = (finalCrustEnergy - initialCrustEnergyJoules) -
                                       parameters.crustRadiogenicEnergyJoules - solarEnergyJoules -
                                       lateralHeatEnergyJoules + emittedEnergy;
    const double netMantleEnergyDelta =
        parameters.mantleRadiogenicEnergyJoules + coreHeatExtracted - mantleToCrustEnergy;
    const double finalMantleEnergy = initialMantleEnergyJoules + netMantleEnergyDelta;
    const auto finalCrustState =
        crustMass > 0.0 ? planetColumns::invertCrustSpecificEnthalpyWithProperties(finalCrustEnergy / crustMass, phase)
                        : planetColumns::CrustThermalState{crustTemperature, 0.0};
    const auto finalMantleState = mantleMass > 0.0
                                      ? planetColumns::invertMantleSpecificEnthalpy(finalMantleEnergy / mantleMass)
                                      : planetColumns::MantleThermalState{mantleTemperature, 0.0};

    return ImplicitTwoNodeResult{
        .mantleEnergyJoules = finalMantleEnergy,
        .mantleTemperatureKelvin = finalMantleState.temperatureKelvin,
        .crustEnergyJoules = finalCrustEnergy,
        .crustTemperatureKelvin = finalCrustState.temperatureKelvin,
        .liquidFraction = finalCrustState.liquidFraction,
        .skinTemperatureKelvin = skinTemperature,
        .radiatedEnergyJoules = emittedEnergy,
        .solarEnergyJoules = solarEnergyJoules,
        .lateralHeatEnergyJoules = lateralHeatEnergyJoules,
        .coreHeatExtractedJoules = coreHeatExtracted,
        .mantleToCrustEnergyJoules = mantleToCrustEnergy,
        .endMantleLiquidFraction = finalMantleState.liquidFraction,
    };
}

ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobility(double initialMantleEnergyJoules,
                                                        double initialCrustEnergyJoules, double crustMeltMobility,
                                                        double mantleMeltMobility,
                                                        double referenceCrustTemperatureKelvin,
                                                        double referenceMantleTemperatureKelvin,
                                                        const ImplicitTwoNodeParameters& parameters) noexcept {
    PreparedImplicitTwoNodeContext context =
        prepareImplicitTwoNodeContext(parameters, crustMeltMobility > minimumTurbulentMagmaConvectionMobility);
    const double initialMantleTemperature =
        parameters.mantleMassKilograms > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / parameters.mantleMassKilograms)
                  .temperatureKelvin
            : referenceMantleTemperatureKelvin;
    const double initialCrustTemperature =
        parameters.crustMassKilograms > 0.0
            ? planetColumns::invertCrustSpecificEnthalpyWithProperties(
                  initialCrustEnergyJoules / parameters.crustMassKilograms, context.crustPhase)
                  .temperatureKelvin
            : initialMantleTemperature;
    return solveImplicitTwoNodeFixedMobilityPrepared(
        initialMantleEnergyJoules, initialCrustEnergyJoules, initialMantleTemperature, initialCrustTemperature,
        crustMeltMobility, mantleMeltMobility, referenceCrustTemperatureKelvin, referenceMantleTemperatureKelvin,
        initialCrustTemperature, parameters, context);
}

} // namespace derivean::simulation::columnThermal::detail
