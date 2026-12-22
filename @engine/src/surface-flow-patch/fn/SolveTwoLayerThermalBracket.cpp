#include "surface-flow-patch/fn/EvaluateTwoLayerThermalResidual.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

double solveBracketedTwoLayerSkinTemperature(const TwoLayerThermalCellSystem& system, double energyScaleJoules,
                                             double currentTemperatureKelvin, double currentResidualJoules,
                                             double currentSlopeJoulesPerKelvin, double lowerTemperatureKelvin,
                                             double upperTemperatureKelvin, double candidateTemperatureKelvin,
                                             bool bracketReady, double initialBulkTemperatureKelvin,
                                             double substrateTemperatureKelvin,
                                             double spaceTemperatureKelvin) noexcept {
    constexpr double localBracketStepKelvin = 4.0;
    double solvedSkinTemperature = currentTemperatureKelvin;
    double unusedDerivative = 0.0;

    if (!bracketReady) {
        if (currentResidualJoules > 0.0) {
            upperTemperatureKelvin = currentTemperatureKelvin;
            const double localLower = std::max(1.0, currentTemperatureKelvin - localBracketStepKelvin);
            double localLowerResidual = 0.0;
            evaluateTwoLayerSkinResidualAndDerivative(system, localLower, localLowerResidual, unusedDerivative);
            if (localLowerResidual < 0.0) {
                lowerTemperatureKelvin = localLower;
                bracketReady = true;
            } else if (localLower <= 1.0) {
                solvedSkinTemperature = 1.0;
            } else {
                upperTemperatureKelvin = localLower;
                lowerTemperatureKelvin = 1.0;
                double minimumResidual = 0.0;
                evaluateTwoLayerSkinResidualAndDerivative(system, lowerTemperatureKelvin, minimumResidual,
                                                          unusedDerivative);
                if (minimumResidual < 0.0) {
                    bracketReady = true;
                } else {
                    solvedSkinTemperature = 1.0;
                }
            }
        } else {
            lowerTemperatureKelvin = currentTemperatureKelvin;
            const double localUpper = currentTemperatureKelvin + localBracketStepKelvin;
            double localUpperResidual = 0.0;
            evaluateTwoLayerSkinResidualAndDerivative(system, localUpper, localUpperResidual, unusedDerivative);
            if (localUpperResidual >= 0.0) {
                upperTemperatureKelvin = localUpper;
                bracketReady = true;
            } else {
                lowerTemperatureKelvin = localUpper;
                upperTemperatureKelvin =
                    std::max({localUpper * 2.0, initialBulkTemperatureKelvin, substrateTemperatureKelvin,
                              spaceTemperatureKelvin, system.liquidusTemperature, 2000.0});
                double upperResidual = 0.0;
                evaluateTwoLayerSkinResidualAndDerivative(system, upperTemperatureKelvin, upperResidual,
                                                          unusedDerivative);
                while (upperResidual < 0.0 && upperTemperatureKelvin < 1.0e6) {
                    upperTemperatureKelvin *= 2.0;
                    evaluateTwoLayerSkinResidualAndDerivative(system, upperTemperatureKelvin, upperResidual,
                                                              unusedDerivative);
                }
                bracketReady = true;
            }
        }
        if (bracketReady) {
            candidateTemperatureKelvin = selectSafeguardedNewtonTemperature(
                currentTemperatureKelvin, currentResidualJoules, currentSlopeJoulesPerKelvin, lowerTemperatureKelvin,
                upperTemperatureKelvin);
        }
    }

    if (bracketReady) {
        solvedSkinTemperature = candidateTemperatureKelvin;
        for (int iteration = 0; iteration < 40; ++iteration) {
            double residualValue = 0.0;
            double slopeValue = 0.0;
            evaluateTwoLayerSkinResidualAndDerivative(system, solvedSkinTemperature, residualValue, slopeValue);
            (residualValue < 0.0 ? lowerTemperatureKelvin : upperTemperatureKelvin) = solvedSkinTemperature;
            if (std::abs(residualValue) <= 1.0e-14 * energyScaleJoules ||
                (upperTemperatureKelvin - lowerTemperatureKelvin) <= 1.0e-14 * solvedSkinTemperature) {
                break;
            }
            solvedSkinTemperature = selectSafeguardedNewtonTemperature(solvedSkinTemperature, residualValue, slopeValue,
                                                                       lowerTemperatureKelvin, upperTemperatureKelvin);
        }
    }
    return solvedSkinTemperature;
}

} // namespace derivean::engine::surfaceFlowPatch
