#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

inline double applyPressureGatedDelamination(
    double targetLayerMassKilograms, double pressureColumnMassKilograms, double totalColumnMassKilograms,
    double cellAreaSquareMeters, double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double thresholdPressurePascals, double excessPressureScalePascals, double delaminationTimescaleSeconds,
    double subcycleDeltaSeconds, double radiogenicRetentionFraction, bool thermalCoupled,
    double upperSpecificEnthalpyJoulesPerKilogram, double& crustEnthalpyJoules,
    double& targetLayerRadiogenicMassKilograms, double& upperMantleMassKilograms, double& upperMantleEnthalpyJoules,
    double& upperMantleRadiogenicMassKilograms, double& slabCoolingDeltaJoules) noexcept {
    if (surfaceGravityMetersPerSecondSquared <= 0.0 || targetLayerMassKilograms <= 0.0 ||
        pressureColumnMassKilograms <= 0.0 || totalColumnMassKilograms <= 0.0) {
        return 0.0;
    }
    const double basePressurePascals =
        (pressureColumnMassKilograms * inverseCellAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    if (basePressurePascals <= thresholdPressurePascals) {
        return 0.0;
    }
    const double excessPressurePascals = basePressurePascals - thresholdPressurePascals;
    const double excessColumnMassKilograms =
        (excessPressurePascals / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters;
    const double delaminationFraction = 1.0 - std::exp(-(subcycleDeltaSeconds / delaminationTimescaleSeconds) *
                                                       (1.0 + excessPressurePascals / excessPressureScalePascals));
    const double delaminatedMassKilograms =
        std::min(targetLayerMassKilograms, excessColumnMassKilograms) * delaminationFraction;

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

// Partition hot buried mafic lower-crustal roots (> 1.0 GPa) directly at the mafic donor into juvenile Archean
// anatectic felsic melt (staying inside the crust with its proportional enthalpy and enriched mafic HPE; Foley et al.
// 2002; Rapp et al. 2003; Johnson et al. 2014) plus dense depleted garnet-pyroxenite/eclogite restite foundering into
// the upper mantle (Kay & Kay 1993; Lee & Anderson 2015). Returns total mafic basalt removed from the mafic layer.
inline double applyMaficRootAnatecticFelsicExtraction(
    double targetBasaltMassKilograms, double totalColumnMassKilograms, double cellAreaSquareMeters,
    double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double crustMeanTemperatureKelvin, double subcycleDeltaSeconds, bool thermalCoupled,
    double upperSpecificEnthalpyJoulesPerKilogram, double& availableMantleMassKilograms,
    double& continentalMassKilograms, double& crustEnthalpyJoules, double& basaltRadiogenicMassKilograms,
    double& continentalRadiogenicMassKilograms, double& upperMantleMassKilograms, double& upperMantleEnthalpyJoules,
    double& upperMantleRadiogenicMassKilograms, double& slabCoolingDeltaJoules,
    double& anatecticFelsicAddedKilogramsOut) noexcept {
    anatecticFelsicAddedKilogramsOut = 0.0;
    if (surfaceGravityMetersPerSecondSquared <= 0.0 || targetBasaltMassKilograms <= 0.0 ||
        totalColumnMassKilograms <= 0.0) {
        return 0.0;
    }
    const double basePressurePascals =
        (totalColumnMassKilograms * inverseCellAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    if (basePressurePascals <= arclogiteTransitionPressurePascals) {
        return 0.0;
    }
    const double excessPressurePascals = basePressurePascals - arclogiteTransitionPressurePascals;
    const double excessColumnMassKilograms =
        (excessPressurePascals / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters;
    const double delaminationFraction =
        1.0 - std::exp(-(subcycleDeltaSeconds / maficArclogiteDelaminationTimescaleSeconds) *
                       (1.0 + excessPressurePascals / maficArclogiteExcessPressureScalePascals));
    const double removedMaficKilograms =
        std::min(targetBasaltMassKilograms, excessColumnMassKilograms) * delaminationFraction;
    if (removedMaficKilograms <= 0.0) {
        return 0.0;
    }

    const double anatecticFelsicKilograms = crustMeanTemperatureKelvin >= maficRootAnatexisTemperatureThresholdKelvin
                                                ? (removedMaficKilograms * maficRootAnatexisFelsicConversionFraction)
                                                : 0.0;
    const double restiteToMantleKilograms = removedMaficKilograms - anatecticFelsicKilograms;
    continentalMassKilograms += anatecticFelsicKilograms;
    availableMantleMassKilograms += restiteToMantleKilograms;
    anatecticFelsicAddedKilogramsOut = anatecticFelsicKilograms;

    if (thermalCoupled) {
        const double restiteColumnFraction = restiteToMantleKilograms / totalColumnMassKilograms;
        const double restiteEnthalpyJoules = std::max(0.0, crustEnthalpyJoules) * restiteColumnFraction;
        const double removedBasaltLayerFraction = removedMaficKilograms / targetBasaltMassKilograms;
        const bool entireLayerFounders = (targetBasaltMassKilograms - removedMaficKilograms) <=
                                         minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters;
        const double availableBasaltRadiogenic = std::max(0.0, basaltRadiogenicMassKilograms);
        const double donorRadiogenicMassKilograms =
            entireLayerFounders ? availableBasaltRadiogenic : (availableBasaltRadiogenic * removedBasaltLayerFraction);
        const double anatecticMassRatio = anatecticFelsicKilograms / removedMaficKilograms;
        const double anatecticRadiogenicMassKilograms =
            std::min(donorRadiogenicMassKilograms,
                     donorRadiogenicMassKilograms * anatecticMassRatio * subductionArcFelsicRadiogenicEnrichmentFactor);
        const double restiteRadiogenicMassKilograms = donorRadiogenicMassKilograms - anatecticRadiogenicMassKilograms;

        basaltRadiogenicMassKilograms -= donorRadiogenicMassKilograms;
        continentalRadiogenicMassKilograms += anatecticRadiogenicMassKilograms;
        crustEnthalpyJoules -= restiteEnthalpyJoules;
        upperMantleMassKilograms += restiteToMantleKilograms;
        upperMantleEnthalpyJoules += restiteEnthalpyJoules;
        upperMantleRadiogenicMassKilograms += restiteRadiogenicMassKilograms;
        slabCoolingDeltaJoules +=
            restiteEnthalpyJoules - restiteToMantleKilograms * upperSpecificEnthalpyJoulesPerKilogram;
    }
    return removedMaficKilograms;
}

} // namespace derivean::simulation::crustEvolution
