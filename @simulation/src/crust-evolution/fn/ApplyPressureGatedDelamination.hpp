#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustRootAnatexis.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] inline bool areDelaminationColumnInputsValid(
    double targetMassKilograms, double pressureColumnMassKilograms, double totalColumnMassKilograms,
    double cellAreaSquareMeters, double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double solidRheologicalFraction) noexcept {
    return std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared > 0.0 &&
           std::isfinite(targetMassKilograms) && targetMassKilograms > 0.0 &&
           std::isfinite(pressureColumnMassKilograms) && pressureColumnMassKilograms > 0.0 &&
           std::isfinite(totalColumnMassKilograms) && totalColumnMassKilograms > 0.0 &&
           std::isfinite(cellAreaSquareMeters) && cellAreaSquareMeters > 0.0 &&
           std::isfinite(inverseCellAreaPerSquareMeter) && inverseCellAreaPerSquareMeter > 0.0 &&
           std::isfinite(subcycleDeltaSeconds) && subcycleDeltaSeconds > 0.0 &&
           std::isfinite(solidRheologicalFraction) && solidRheologicalFraction > 0.0;
}

[[nodiscard]] inline bool areLocalRootThermalAndMantleInputsValid(
    const secularThermal::SecularThermalCellState& thermal, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, bool coupled, double upperMantleMassKilograms, double upperMantleEnthalpyJoules,
    double upperMantleRadiogenicKilograms) noexcept {
    if (!std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(thermal.surfaceTemperatureKelvin) || thermal.surfaceTemperatureKelvin < 0.0 ||
        !std::isfinite(thermal.mantlePotentialTemperatureKelvin) || thermal.mantlePotentialTemperatureKelvin < 0.0) {
        return false;
    }
    return !coupled || (std::isfinite(upperMantleMassKilograms) && upperMantleMassKilograms > 0.0 &&
                        std::isfinite(upperMantleEnthalpyJoules) && upperMantleEnthalpyJoules > 0.0 &&
                        std::isfinite(upperMantleRadiogenicKilograms));
}

// Pressure-gated solid-layer delamination back into the upper mantle (Kay & Kay 1993; Lee & Anderson 2015) using
// exact generalized mixed-column Bernoulli relaxation gated by solidRheologicalFraction (required parameter).
inline double applyPressureGatedDelamination(
    double targetLayerMassKilograms, double pressureColumnMassKilograms, double totalColumnMassKilograms,
    double cellAreaSquareMeters, double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double thresholdPressurePascals, double excessPressureScalePascals, double delaminationTimescaleSeconds,
    double subcycleDeltaSeconds, double radiogenicRetentionFraction, bool thermalCoupled,
    double upperSpecificEnthalpyJoulesPerKilogram, double& crustEnthalpyJoules,
    double& targetLayerRadiogenicMassKilograms, double& upperMantleMassKilograms, double& upperMantleEnthalpyJoules,
    double& upperMantleRadiogenicMassKilograms, double& slabCoolingDeltaJoules,
    double solidRheologicalFraction) noexcept {
    if (!areDelaminationColumnInputsValid(targetLayerMassKilograms, pressureColumnMassKilograms,
                                          totalColumnMassKilograms, cellAreaSquareMeters, inverseCellAreaPerSquareMeter,
                                          surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
                                          solidRheologicalFraction)) {
        return 0.0;
    }
    const double basePressurePascals =
        (pressureColumnMassKilograms * inverseCellAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    if (!std::isfinite(basePressurePascals) || basePressurePascals <= thresholdPressurePascals) {
        return 0.0;
    }
    const double excessPressurePascals = basePressurePascals - thresholdPressurePascals;
    const double excessColumnMassKilograms =
        (excessPressurePascals / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters;
    const double removableMassKilograms = std::min(targetLayerMassKilograms, excessColumnMassKilograms);
    const double removablePressurePascals =
        (removableMassKilograms * inverseCellAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    const double delaminationFraction = computePressureDelaminationRemovedFraction(
        excessPressurePascals, removablePressurePascals, 0.0, excessPressureScalePascals, delaminationTimescaleSeconds,
        subcycleDeltaSeconds, solidRheologicalFraction);
    const double delaminatedMassKilograms = removableMassKilograms * delaminationFraction;

    if (thermalCoupled && delaminatedMassKilograms > 0.0) {
        const double columnFraction = delaminatedMassKilograms / totalColumnMassKilograms;
        const double layerFraction = delaminatedMassKilograms / targetLayerMassKilograms;
        const double delaminatedEnthalpyJoules = std::max(0.0, crustEnthalpyJoules) * columnFraction;
        const bool entireLayerFounders = (targetLayerMassKilograms - delaminatedMassKilograms) <=
                                         minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters;
        const double effectiveRadiogenicWeight = entireLayerFounders ? 1.0 : radiogenicRetentionFraction;
        const double delaminatedRadiogenicMassKilograms =
            std::min(std::max(0.0, targetLayerRadiogenicMassKilograms),
                     std::max(0.0, targetLayerRadiogenicMassKilograms) * effectiveRadiogenicWeight * layerFraction);
        crustEnthalpyJoules -= delaminatedEnthalpyJoules;
        targetLayerRadiogenicMassKilograms -= delaminatedRadiogenicMassKilograms;
        upperMantleMassKilograms += delaminatedMassKilograms;
        upperMantleEnthalpyJoules += delaminatedEnthalpyJoules;
        upperMantleRadiogenicMassKilograms += delaminatedRadiogenicMassKilograms;
        slabCoolingDeltaJoules +=
            delaminatedEnthalpyJoules - delaminatedMassKilograms * upperSpecificEnthalpyJoulesPerKilogram;
    }
    return delaminatedMassKilograms;
}

// Single trapezoidal-safe generalized-Bernoulli substep for solid mafic arclogite delamination + dry anatexis:
// uses 0.5 * (startRootSolid + endRootSolid) so depressurization crossing T_liquidus never wipes out an active step
// to 0, while capping strictly at the exact liquidus-crossing mass whenever endRootSolid reaches 0.
[[nodiscard]] inline double computeSubstepMaficRootRemovedMassKilograms(
    double basePressurePascals, double excessPressurePascals, double removableMassKilograms,
    double removablePressurePascals, double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double maficRootTemperatureKelvin, double substepSeconds, double clampedCrustSolid,
    double& anatecticFelsicFractionOutput) noexcept {
    anatecticFelsicFractionOutput = 0.0;
    const double startRootSolid = std::clamp(
        1.0 - computeDryMaficRootPartialMeltFraction(maficRootTemperatureKelvin, basePressurePascals), 0.0, 1.0);
    if (startRootSolid <= 0.0) {
        return 0.0;
    }
    const double startFelsicFraction =
        computeMaficRootAnatecticFelsicFraction(maficRootTemperatureKelvin, basePressurePascals);
    const double predictedRemoved =
        removableMassKilograms *
        computePressureDelaminationRemovedFraction(excessPressurePascals, removablePressurePascals, startFelsicFraction,
                                                   maficArclogiteExcessPressureScalePascals,
                                                   maficArclogiteDelaminationTimescaleSeconds, substepSeconds,
                                                   clampedCrustSolid * startRootSolid);
    const double pressureScale = inverseCellAreaPerSquareMeter * surfaceGravityMetersPerSecondSquared;
    const double endBasePressure =
        std::max(arclogiteTransitionPressurePascals,
                 basePressurePascals - (1.0 - startFelsicFraction) * predictedRemoved * pressureScale);
    const double endRootSolid =
        std::clamp(1.0 - computeDryMaficRootPartialMeltFraction(maficRootTemperatureKelvin, endBasePressure), 0.0, 1.0);
    const double endFelsicFraction =
        computeMaficRootAnatecticFelsicFraction(maficRootTemperatureKelvin, endBasePressure);
    const double effectiveRootSolid = 0.5 * (startRootSolid + endRootSolid);
    anatecticFelsicFractionOutput = 0.5 * (startFelsicFraction + endFelsicFraction);
    double removedMass = removableMassKilograms *
                         computePressureDelaminationRemovedFraction(
                             excessPressurePascals, removablePressurePascals, anatecticFelsicFractionOutput,
                             maficArclogiteExcessPressureScalePascals, maficArclogiteDelaminationTimescaleSeconds,
                             substepSeconds, clampedCrustSolid * effectiveRootSolid);
    if (endRootSolid <= 0.0 && predictedRemoved > 0.0) {
        double lowMass = 0.0;
        double highMass = std::min(removableMassKilograms, predictedRemoved);
        const double restiteShare = std::max(1.0e-6, 1.0 - anatecticFelsicFractionOutput);
        for (int iteration = 0; iteration < 24; ++iteration) {
            const double midpointMass = 0.5 * (lowMass + highMass);
            const double midpointPressure = std::max(arclogiteTransitionPressurePascals,
                                                     basePressurePascals - restiteShare * midpointMass * pressureScale);
            if (computeDryMaficRootPartialMeltFraction(maficRootTemperatureKelvin, midpointPressure) < 1.0) {
                lowMass = midpointMass;
            } else {
                highMass = midpointMass;
            }
        }
        removedMass = std::min(removedMass, lowMass);
    }
    return removedMass;
}

[[nodiscard]] inline double evaluateLiveColumnMohoTemperatureKelvin(
    const secularThermal::SecularThermalCellState& thermal, double crustMeanTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double inverseAreaPerSquareMeter, bool coupled,
    double basaltMassKilograms, double continentalMassKilograms, double sedimentMassKilograms,
    double upperMantleMassKilograms, double upperMantleEnthalpyJoules) noexcept {
    const double candidateMantleKelvin = coupled ? secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
                                                       upperMantleEnthalpyJoules / upperMantleMassKilograms, 1.0,
                                                       thermal.mantlePotentialTemperatureKelvin)
                                                 : thermal.mantlePotentialTemperatureKelvin;
    const double basaltThicknessMeters =
        (basaltMassKilograms * inverseAreaPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter;
    const double felsicAndSedimentResistance =
        ((continentalMassKilograms * inverseAreaPerSquareMeter) /
         (continentalFelsicDensityKilogramsPerCubicMeter * continentalFelsicThermalConductivityWattsPerMeterKelvin)) +
        ((sedimentMassKilograms * inverseAreaPerSquareMeter) /
         (sedimentDensityKilogramsPerCubicMeter * sedimentThermalConductivityWattsPerMeterKelvin));
    return computeCrustMohoTemperatureKelvin(thermal.surfaceTemperatureKelvin, crustMeanTemperatureKelvin,
                                             candidateMantleKelvin, basaltThicknessMeters, felsicAndSedimentResistance,
                                             surfaceGravityMetersPerSecondSquared);
}

[[nodiscard]] inline double predictMidpointMaficRootMohoTemperatureKelvin(
    const secularThermal::SecularThermalCellState& thermal, double crustMeanTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    bool coupled, double startMohoKelvin, double substepSeconds, double crustSolidRheologicalFraction,
    double basaltMassKilograms, double continentalMassKilograms, double sedimentMassKilograms,
    double crustEnthalpyJoules, double upperMantleMassKilograms, double upperMantleEnthalpyJoules) noexcept {
    const double liveTotal = basaltMassKilograms + continentalMassKilograms + sedimentMassKilograms;
    const double basePressure = (liveTotal * inverseAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    if (basePressure <= arclogiteTransitionPressurePascals) {
        return startMohoKelvin;
    }
    const double excessPressure = basePressure - arclogiteTransitionPressurePascals;
    const double removableMass =
        std::min(basaltMassKilograms, (excessPressure / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters);
    double predictedFelsicFraction = 0.0;
    const double halfPredictedRemoved = computeSubstepMaficRootRemovedMassKilograms(
        basePressure, excessPressure, removableMass,
        (removableMass * inverseAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared, inverseAreaPerSquareMeter,
        surfaceGravityMetersPerSecondSquared, startMohoKelvin, 0.5 * substepSeconds, crustSolidRheologicalFraction,
        predictedFelsicFraction);
    if (halfPredictedRemoved <= 0.0) {
        return startMohoKelvin;
    }
    const double halfFelsic = halfPredictedRemoved * predictedFelsicFraction;
    const double halfRestite = halfPredictedRemoved - halfFelsic;
    const double halfRestiteEnthalpy = coupled ? (std::max(0.0, crustEnthalpyJoules) * (halfRestite / liveTotal)) : 0.0;
    return evaluateLiveColumnMohoTemperatureKelvin(
        thermal, crustMeanTemperatureKelvin, surfaceGravityMetersPerSecondSquared, inverseAreaPerSquareMeter, coupled,
        std::max(0.0, basaltMassKilograms - halfPredictedRemoved), continentalMassKilograms + halfFelsic,
        sedimentMassKilograms, coupled ? (upperMantleMassKilograms + halfRestite) : upperMantleMassKilograms,
        coupled ? (upperMantleEnthalpyJoules + halfRestiteEnthalpy) : upperMantleEnthalpyJoules);
}

} // namespace derivean::simulation::crustEvolution
