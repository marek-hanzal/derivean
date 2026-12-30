#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnThermal::detail {

struct DepressedQuarticTwoNodeSolution {
    double crustTemperatureKelvin = 0.0;
    double skinTemperatureKelvin = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double emittedEnergyJoules = 0.0;
};

struct DepressedQuarticSegmentInputs {
    double initialCrustEnergyJoules = 0.0;
    double crustMassKilograms = 0.0;
    double crustMeltingSpecificHeatJoulesPerKilogramKelvin = 0.0;
    double radiationFactor = 0.0;
    double cosmicBackgroundFourthPower = 0.0;
    double areaDuration = 0.0;
    double totalDownwellingFluxWattsPerSquareMeter = 0.0;
    double surfaceConductanceWattsPerSquareMeterKelvin = 0.0;
    double mantleCrustConductanceTime = 0.0;
    double coreConductanceAdiabatTime = 0.0;
    double mantleSolidCapacityJoulesPerKelvin = 0.0;
    double mantleMeltingCapacityJoulesPerKelvin = 0.0;
    double inverseMantleSolidDenominator = 0.0;
    double inverseMantleMeltingDenominator = 0.0;
    double mantleLatentEnergyTotalJoules = 0.0;
    double mantleSolidusRightHandThreshold = 0.0;
    double mantleLiquidusRightHandThreshold = 0.0;
    double mantleRightHandBase = 0.0;
    double crustRadiogenicEnergyJoules = 0.0;
    double initialSkinTemperatureGuessKelvin = 0.0;
    planetColumns::CrustPhaseProperties crustPhase{};
    planetColumns::MantlePhaseProperties mantlePhase{};
};

[[nodiscard]] inline std::uint8_t classifyCrustEnthalpySegment(
    double crustTemperatureKelvin, const planetColumns::CrustPhaseProperties& phase) noexcept {
    if (crustTemperatureKelvin <= phase.solidusTemperatureKelvin) {
        return 0U;
    }
    return (crustTemperatureKelvin >= phase.liquidusTemperatureKelvin) ? 2U : 1U;
}

[[nodiscard]] inline std::uint8_t classifyMantleEnthalpySegment(double mantleRightHandSide, double solidusThreshold,
                                                                double liquidusThreshold) noexcept {
    if (mantleRightHandSide <= solidusThreshold) {
        return 0U;
    }
    return (mantleRightHandSide >= liquidusThreshold) ? 2U : 1U;
}

// Exact algebraic elimination of T_m(T_c) and T_c(T_s) on a fixed pair of piecewise-linear crust/mantle enthalpy
// segments reduces the coupled Backward-Euler system to one depressed quartic R*T_s^4 + lambda*T_s = rhs. Because the
// full coupled residual is strictly increasing in T_c, any self-consistent interior root on any segment pair is
// mathematically guaranteed to be the unique exact global Backward-Euler root.
[[nodiscard]] inline bool trySolveDepressedQuarticSegment(const DepressedQuarticSegmentInputs& inputs,
                                                          std::uint8_t crustSegment, std::uint8_t mantleSegment,
                                                          DepressedQuarticTwoNodeSolution& solutionOut,
                                                          std::uint8_t& actualCrustSegmentOut,
                                                          std::uint8_t& actualMantleSegmentOut) noexcept {
    double crustCapacity = inputs.crustMassKilograms * inputs.crustPhase.specificHeatJoulesPerKilogramKelvin;
    double crustEnergyOffset = 0.0;
    if (crustSegment == 1U) {
        crustCapacity = inputs.crustMassKilograms * inputs.crustMeltingSpecificHeatJoulesPerKilogramKelvin;
        crustEnergyOffset = -inputs.crustMassKilograms *
                            (inputs.crustMeltingSpecificHeatJoulesPerKilogramKelvin -
                             inputs.crustPhase.specificHeatJoulesPerKilogramKelvin) *
                            inputs.crustPhase.solidusTemperatureKelvin;
    } else if (crustSegment == 2U) {
        crustEnergyOffset = inputs.crustMassKilograms * inputs.crustPhase.latentHeatJoulesPerKilogram;
    }

    double mantleNonCouplingCapacity = 0.0;
    double mantleInverseDenominator = 0.0;
    double mantleIntercept = 0.0;
    if (mantleSegment == 0U) {
        mantleNonCouplingCapacity = inputs.mantleSolidCapacityJoulesPerKelvin + inputs.coreConductanceAdiabatTime;
        mantleInverseDenominator = inputs.inverseMantleSolidDenominator;
        mantleIntercept = inputs.mantleRightHandBase * mantleInverseDenominator;
    } else if (mantleSegment == 2U) {
        mantleNonCouplingCapacity = inputs.mantleSolidCapacityJoulesPerKelvin + inputs.coreConductanceAdiabatTime;
        mantleInverseDenominator = inputs.inverseMantleSolidDenominator;
        mantleIntercept =
            (inputs.mantleRightHandBase - inputs.mantleLatentEnergyTotalJoules) * mantleInverseDenominator;
    } else {
        mantleNonCouplingCapacity = inputs.mantleMeltingCapacityJoulesPerKelvin + inputs.coreConductanceAdiabatTime;
        mantleInverseDenominator = inputs.inverseMantleMeltingDenominator;
        mantleIntercept =
            inputs.mantlePhase.solidusTemperatureKelvin +
            (inputs.mantleRightHandBase - inputs.mantleSolidusRightHandThreshold) * mantleInverseDenominator;
    }

    // Compute (1 - dT_m/dT_c) = (C_m + K_core * adiabat) / D without subtraction to avoid cancellation at huge K_mc.
    const double effectiveHeatCapacity =
        crustCapacity + inputs.mantleCrustConductanceTime * (mantleNonCouplingCapacity * mantleInverseDenominator);
    const double interiorEnergySupply = inputs.initialCrustEnergyJoules + inputs.crustRadiogenicEnergyJoules -
                                        crustEnergyOffset + inputs.mantleCrustConductanceTime * mantleIntercept;
    const double surfaceConductanceAreaTime = inputs.surfaceConductanceWattsPerSquareMeterKelvin * inputs.areaDuration;
    const double totalDenominator = effectiveHeatCapacity + surfaceConductanceAreaTime;
    if (!(totalDenominator > 0.0) || !std::isfinite(interiorEnergySupply)) {
        return false;
    }

    const double seriesConductance =
        (inputs.surfaceConductanceWattsPerSquareMeterKelvin * effectiveHeatCapacity) / totalDenominator;
    const double quarticRightHandSide =
        inputs.totalDownwellingFluxWattsPerSquareMeter +
        (inputs.surfaceConductanceWattsPerSquareMeterKelvin * interiorEnergySupply) / totalDenominator;
    if (!(quarticRightHandSide > 0.0) || !std::isfinite(quarticRightHandSide)) {
        return false;
    }

    const double skinTemperature = solveDepressedQuarticTemperatureKelvin(
        inputs.radiationFactor, seriesConductance, quarticRightHandSide, inputs.initialSkinTemperatureGuessKelvin);
    if (!(skinTemperature > minimumRadiativeSkinTemperatureKelvin) || !std::isfinite(skinTemperature)) {
        return false;
    }
    const double crustTemperature =
        (surfaceConductanceAreaTime * skinTemperature + interiorEnergySupply) / totalDenominator;
    if (!(crustTemperature >= cosmicMicrowaveBackgroundTemperatureKelvin) || !std::isfinite(crustTemperature)) {
        return false;
    }
    if (!((inputs.totalDownwellingFluxWattsPerSquareMeter +
           inputs.surfaceConductanceWattsPerSquareMeterKelvin * crustTemperature) > 0.0)) {
        return false;
    }

    const double mantleRightHandSide =
        inputs.mantleRightHandBase + inputs.mantleCrustConductanceTime * crustTemperature;
    actualCrustSegmentOut = classifyCrustEnthalpySegment(crustTemperature, inputs.crustPhase);
    actualMantleSegmentOut = classifyMantleEnthalpySegment(mantleRightHandSide, inputs.mantleSolidusRightHandThreshold,
                                                           inputs.mantleLiquidusRightHandThreshold);
    if (actualCrustSegmentOut != crustSegment || actualMantleSegmentOut != mantleSegment) {
        solutionOut.crustTemperatureKelvin = crustTemperature;
        solutionOut.skinTemperatureKelvin = skinTemperature;
        return false;
    }

    double mantleTemperature = 0.0;
    if (mantleSegment == 0U) {
        mantleTemperature = mantleRightHandSide * inputs.inverseMantleSolidDenominator;
    } else if (mantleSegment == 2U) {
        mantleTemperature =
            (mantleRightHandSide - inputs.mantleLatentEnergyTotalJoules) * inputs.inverseMantleSolidDenominator;
    } else {
        mantleTemperature =
            inputs.mantlePhase.solidusTemperatureKelvin +
            (mantleRightHandSide - inputs.mantleSolidusRightHandThreshold) * inputs.inverseMantleMeltingDenominator;
    }
    const double skinSquared = skinTemperature * skinTemperature;
    const double skinFourthPower = skinSquared * skinSquared;
    solutionOut = DepressedQuarticTwoNodeSolution{
        .crustTemperatureKelvin = crustTemperature,
        .skinTemperatureKelvin = skinTemperature,
        .mantleTemperatureKelvin = mantleTemperature,
        .emittedEnergyJoules =
            inputs.radiationFactor * (skinFourthPower - inputs.cosmicBackgroundFourthPower) * inputs.areaDuration,
    };
    return true;
}

} // namespace derivean::simulation::columnThermal::detail
