#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

inline double applyPressureGatedDelamination(
    double targetLayerMassKilograms, double totalColumnMassKilograms, double cellAreaSquareMeters,
    double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared, double thresholdPressurePascals,
    double excessPressureScalePascals, double delaminationTimescaleSeconds, double subcycleDeltaSeconds,
    double radiogenicRetentionFraction, bool thermalCoupled, double upperSpecificEnthalpyJoulesPerKilogram,
    double& crustEnthalpyJoules, double& targetLayerRadiogenicMassKilograms, double& upperMantleMassKilograms,
    double& upperMantleEnthalpyJoules, double& upperMantleRadiogenicMassKilograms,
    double& slabCoolingDeltaJoules) noexcept {
    if (surfaceGravityMetersPerSecondSquared <= 0.0 || targetLayerMassKilograms <= 0.0 ||
        totalColumnMassKilograms <= 0.0) {
        return 0.0;
    }
    const double basePressurePascals =
        (totalColumnMassKilograms * inverseCellAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
    if (basePressurePascals <= thresholdPressurePascals) {
        return 0.0;
    }
    const double excessPressurePascals = basePressurePascals - thresholdPressurePascals;
    const double excessColumnMassKilograms =
        (excessPressurePascals / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters;
    const double linearFactor = 1.0 - std::exp(-subcycleDeltaSeconds / delaminationTimescaleSeconds);
    const double nonlinearFactor = 1.0 - std::exp(-(subcycleDeltaSeconds / delaminationTimescaleSeconds) *
                                                  (1.0 + excessPressurePascals / excessPressureScalePascals));
    const double delaminatedMassKilograms =
        std::min(targetLayerMassKilograms, excessColumnMassKilograms) * std::max(linearFactor, nonlinearFactor);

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

} // namespace derivean::simulation::crustEvolution
