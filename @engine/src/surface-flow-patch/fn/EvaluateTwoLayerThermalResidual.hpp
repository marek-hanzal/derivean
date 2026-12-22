#pragma once

#include "surface-flow-patch/schema/TwoLayerThermalCellSystem.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

// Exact closed-form inverse of M_bulk * u(T_bulk) + K_bulk * T_bulk = R_bulk(T_skin) across the three
// piecewise-linear enthalpy branches (solid, crystallizing mush, liquid), using precomputed cell invariants.
inline void solveBulkTemperatureGivenSkinFast(const TwoLayerThermalCellSystem& system, double skinTemperatureKelvin,
                                              double& bulkTemperatureKelvinOut,
                                              double& derivativeWithRespectToSkinOut) noexcept {
    if (!(system.baseSlope > 0.0)) {
        bulkTemperatureKelvinOut = std::max(1.0, skinTemperatureKelvin);
        derivativeWithRespectToSkinOut = 0.0;
        return;
    }
    const double rightHandSide =
        system.bulkConstantRightHandSideJoules + system.exchangeConductanceJoulesPerKelvin * skinTemperatureKelvin;
    if (rightHandSide <= system.solidusRightHandSide || !system.hasMushBand) {
        bulkTemperatureKelvinOut = std::max(1.0, rightHandSide / system.baseSlope);
        derivativeWithRespectToSkinOut = system.exchangeConductanceJoulesPerKelvin / system.baseSlope;
        return;
    }
    if (rightHandSide < system.liquidusRightHandSide) {
        const double temperature =
            system.solidusTemperature + (rightHandSide - system.solidusRightHandSide) / system.mushSlope;
        bulkTemperatureKelvinOut = std::max(1.0, temperature);
        derivativeWithRespectToSkinOut = system.exchangeConductanceJoulesPerKelvin / system.mushSlope;
        return;
    }
    const double temperature = (rightHandSide - system.bulkMassKilograms * system.latentHeat) / system.baseSlope;
    bulkTemperatureKelvinOut = std::max(1.0, temperature);
    derivativeWithRespectToSkinOut = system.exchangeConductanceJoulesPerKelvin / system.baseSlope;
}

inline void evaluateTwoLayerSkinResidualAndDerivative(const TwoLayerThermalCellSystem& system,
                                                      double skinTemperatureKelvin, double& residualOut,
                                                      double& derivativeOut) noexcept {
    double bulkTemperatureKelvin = 0.0;
    double bulkDerivativeWithRespectToSkin = 0.0;
    solveBulkTemperatureGivenSkinFast(system, skinTemperatureKelvin, bulkTemperatureKelvin,
                                      bulkDerivativeWithRespectToSkin);
    const double safeSkinTemperature = std::max(0.0, skinTemperatureKelvin);
    double skinLiquidFraction = 0.0;
    if (safeSkinTemperature > system.solidusTemperature) {
        skinLiquidFraction = (safeSkinTemperature >= system.liquidusTemperature || !system.hasMushBand)
                                 ? 1.0
                                 : ((safeSkinTemperature - system.solidusTemperature) / system.mushBandWidthKelvin);
    }
    const double skinInternalEnergy =
        system.skinMassKilograms * (system.specificHeat * safeSkinTemperature + system.latentHeat * skinLiquidFraction);
    const double skinTemperatureSquared = skinTemperatureKelvin * skinTemperatureKelvin;
    const double skinTemperatureCubed = skinTemperatureSquared * skinTemperatureKelvin;
    residualOut = skinInternalEnergy +
                  system.radiationCoefficientJoulesPerKelvinFourth * (skinTemperatureCubed * skinTemperatureKelvin) +
                  system.exchangeConductanceJoulesPerKelvin * (skinTemperatureKelvin - bulkTemperatureKelvin) -
                  system.skinConstantSourceEnergyJoules;
    const bool inMushBand = system.hasMushBand && skinTemperatureKelvin >= system.solidusTemperature &&
                            skinTemperatureKelvin <= system.liquidusTemperature;
    const double skinHeatCapacity = system.specificHeat + (inMushBand ? system.latentCapacitySlope : 0.0);
    derivativeOut = system.skinMassKilograms * skinHeatCapacity +
                    4.0 * system.radiationCoefficientJoulesPerKelvinFourth * skinTemperatureCubed +
                    system.exchangeConductanceJoulesPerKelvin * (1.0 - bulkDerivativeWithRespectToSkin);
}

[[nodiscard]] inline double selectSafeguardedNewtonTemperature(double currentTemperatureKelvin, double residualJoules,
                                                               double slopeJoulesPerKelvin,
                                                               double lowerTemperatureKelvin,
                                                               double upperTemperatureKelvin) noexcept {
    double candidateTemperature = (slopeJoulesPerKelvin > 0.0)
                                      ? (currentTemperatureKelvin - residualJoules / slopeJoulesPerKelvin)
                                      : (0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin));
    if (!std::isfinite(candidateTemperature) || candidateTemperature <= lowerTemperatureKelvin ||
        candidateTemperature >= upperTemperatureKelvin) {
        candidateTemperature = 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
    }
    return candidateTemperature;
}

// Cold-path safeguarded bracket discovery and monotone Newton-bisection refinement for the implicit two-layer skin ODE.
[[nodiscard]] double solveBracketedTwoLayerSkinTemperature(
    const TwoLayerThermalCellSystem& system, double energyScaleJoules, double currentTemperatureKelvin,
    double currentResidualJoules, double currentSlopeJoulesPerKelvin, double lowerTemperatureKelvin,
    double upperTemperatureKelvin, double candidateTemperatureKelvin, bool bracketReady,
    double initialBulkTemperatureKelvin, double substrateTemperatureKelvin, double spaceTemperatureKelvin) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
