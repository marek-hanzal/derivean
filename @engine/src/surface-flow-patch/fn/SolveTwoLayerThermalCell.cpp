// Cohesive coupled implicit Backward-Euler two-layer bulk+skin thermal cell solver (286 lines): closed-form
// piecewise-linear bulk inverse plus fast monotone Newton with safeguarded bracket fallback.
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

struct BulkGivenSkinSolution {
    double bulkTemperatureKelvin = 0.0;
    double derivativeWithRespectToSkin = 0.0;
};

struct PrecomputedCellThermalBranches {
    double specificHeat = 1.0;
    double latentHeat = 0.0;
    double solidusTemperature = 0.0;
    double liquidusTemperature = 0.0;
    double mushBandWidthKelvin = 0.0;
    double latentCapacitySlope = 0.0;
    double bulkMassKilograms = 0.0;
    double bulkConstantRightHandSideJoules = 0.0;
    double exchangeConductanceJoulesPerKelvin = 0.0;
    double baseSlope = 0.0;
    double solidusRightHandSide = 0.0;
    double liquidusRightHandSide = 0.0;
    double mushSlope = 0.0;
    bool hasMushBand = false;
};

// Exact closed-form inverse of M_bulk * u(T_bulk) + K_bulk * T_bulk = R_bulk(T_skin) across the three
// piecewise-linear enthalpy branches (solid, crystallizing mush, liquid), using precomputed cell invariants.
[[nodiscard]] BulkGivenSkinSolution solveBulkTemperatureGivenSkinFast(const PrecomputedCellThermalBranches& branches,
                                                                      double skinTemperatureKelvin) noexcept {
    if (!(branches.baseSlope > 0.0)) {
        return {std::max(1.0, skinTemperatureKelvin), 0.0};
    }
    const double rightHandSide =
        branches.bulkConstantRightHandSideJoules + branches.exchangeConductanceJoulesPerKelvin * skinTemperatureKelvin;
    if (rightHandSide <= branches.solidusRightHandSide || !branches.hasMushBand) {
        return {std::max(1.0, rightHandSide / branches.baseSlope),
                branches.exchangeConductanceJoulesPerKelvin / branches.baseSlope};
    }
    if (rightHandSide < branches.liquidusRightHandSide) {
        const double temperature =
            branches.solidusTemperature + (rightHandSide - branches.solidusRightHandSide) / branches.mushSlope;
        return {std::max(1.0, temperature), branches.exchangeConductanceJoulesPerKelvin / branches.mushSlope};
    }
    const double temperature = (rightHandSide - branches.bulkMassKilograms * branches.latentHeat) / branches.baseSlope;
    return {std::max(1.0, temperature), branches.exchangeConductanceJoulesPerKelvin / branches.baseSlope};
}

} // namespace

CoupledTwoLayerThermalResult solveCoupledTwoLayerCellTemperatures(
    const SurfaceFlowCellState& cell, double bulkMassKilograms, double skinMassKilograms, double areaSquareMeters,
    double substepSeconds, double bulkInitialEnergyJoules, double skinInitialEnergyJoules,
    double exchangeConductanceWattsPerSquareMeterKelvin, double spaceTemperatureKelvin,
    double initialBulkTemperatureKelvin, double initialSkinTemperatureKelvin,
    double greenhouseBlanketingFactor) noexcept {
    const double areaStep = areaSquareMeters * substepSeconds;
    const double effectiveEmissivity =
        computeEffectiveRadiativeEmissivity(cell.surfaceEmissivity, greenhouseBlanketingFactor);
    const double radiationCoefficient =
        effectiveEmissivity * simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * areaStep;
    const double substrateConductanceEnergy =
        std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) * areaStep;
    const double exchangeConductanceEnergy = std::max(0.0, exchangeConductanceWattsPerSquareMeterKelvin) * areaStep;
    const double totalBulkLinearConductance = substrateConductanceEnergy + exchangeConductanceEnergy;
    const double bulkConstantRightHandSide =
        bulkInitialEnergyJoules + substrateConductanceEnergy * std::max(0.0, cell.substrateTemperatureKelvin);

    const double absorbedSolarEnergy = std::max(0.0, 1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                       std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) * areaStep;
    const double spaceTemperatureSquared = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const double skinConstantSourceEnergy = skinInitialEnergyJoules + absorbedSolarEnergy +
                                            radiationCoefficient * (spaceTemperatureSquared * spaceTemperatureSquared);
    const double baseSpecificHeat = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double latentHeat = std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram);
    const double solidusTemperature = cell.solidusTemperatureKelvin;
    const double liquidusTemperature = cell.liquidusTemperatureKelvin;
    const double mushBandWidthKelvin = liquidusTemperature - solidusTemperature;
    const bool hasMushBand = mushBandWidthKelvin > 0.0;
    const double latentCapacitySlope = hasMushBand ? (latentHeat / mushBandWidthKelvin) : 0.0;
    const double baseSlope = bulkMassKilograms * baseSpecificHeat + totalBulkLinearConductance;
    const PrecomputedCellThermalBranches branches{
        .specificHeat = baseSpecificHeat,
        .latentHeat = latentHeat,
        .solidusTemperature = solidusTemperature,
        .liquidusTemperature = liquidusTemperature,
        .mushBandWidthKelvin = mushBandWidthKelvin,
        .latentCapacitySlope = latentCapacitySlope,
        .bulkMassKilograms = bulkMassKilograms,
        .bulkConstantRightHandSideJoules = bulkConstantRightHandSide,
        .exchangeConductanceJoulesPerKelvin = exchangeConductanceEnergy,
        .baseSlope = baseSlope,
        .solidusRightHandSide = baseSlope * solidusTemperature,
        .liquidusRightHandSide = baseSlope * liquidusTemperature + bulkMassKilograms * latentHeat,
        .mushSlope = bulkMassKilograms * (baseSpecificHeat + latentCapacitySlope) + totalBulkLinearConductance,
        .hasMushBand = hasMushBand,
    };

    const auto evaluateResidualAndDerivative = [&](double skinTemperature, double& residualOut,
                                                   double& derivativeOut) noexcept {
        const BulkGivenSkinSolution bulkSolution = solveBulkTemperatureGivenSkinFast(branches, skinTemperature);
        const double safeSkinTemperature = std::max(0.0, skinTemperature);
        double skinLiquidFraction = 0.0;
        if (safeSkinTemperature > solidusTemperature) {
            skinLiquidFraction = (safeSkinTemperature >= liquidusTemperature || !hasMushBand)
                                     ? 1.0
                                     : ((safeSkinTemperature - solidusTemperature) / mushBandWidthKelvin);
        }
        const double skinInternalEnergy =
            skinMassKilograms * (baseSpecificHeat * safeSkinTemperature + latentHeat * skinLiquidFraction);
        const double skinTemperatureSquared = skinTemperature * skinTemperature;
        const double skinTemperatureCubed = skinTemperatureSquared * skinTemperature;
        residualOut = skinInternalEnergy + radiationCoefficient * (skinTemperatureCubed * skinTemperature) +
                      exchangeConductanceEnergy * (skinTemperature - bulkSolution.bulkTemperatureKelvin) -
                      skinConstantSourceEnergy;
        const bool inMushBand =
            hasMushBand && skinTemperature >= solidusTemperature && skinTemperature <= liquidusTemperature;
        const double skinHeatCapacity = baseSpecificHeat + (inMushBand ? latentCapacitySlope : 0.0);
        derivativeOut = skinMassKilograms * skinHeatCapacity + 4.0 * radiationCoefficient * skinTemperatureCubed +
                        exchangeConductanceEnergy * (1.0 - bulkSolution.derivativeWithRespectToSkin);
    };

    const double energyScale = std::max(std::abs(skinConstantSourceEnergy), 1.0);
    const double initialTemperature = std::max(1.0, initialSkinTemperatureKelvin);
    double initialResidual = 0.0;
    double initialSlope = 0.0;
    evaluateResidualAndDerivative(initialTemperature, initialResidual, initialSlope);

    double solvedSkinTemperature = initialTemperature;
    if (std::abs(initialResidual) > 1.0e-14 * energyScale) {
        constexpr double localBracketStepKelvin = 4.0;
        double lowerTemperature = 1.0;
        double upperTemperature = initialTemperature;
        double candidateTemperature = initialTemperature;
        bool bracketReady = false;
        bool alreadyConverged = false;
        double unusedDerivative = 0.0;

        // R(T) is strictly monotonically increasing on [1, inf) and smooth+convex within each enthalpy branch.
        // Run up to 3 fast Newton steps directly from initialTemperature: typical 0.05 s cooling steps converge
        // monotonically from above to < 1e-14 relative energy residual in 2 iterations without bracket overhead.
        double currentTemperature = initialTemperature;
        double currentResidual = initialResidual;
        double currentSlope = initialSlope;
        for (int fastIteration = 0; fastIteration < 3; ++fastIteration) {
            if (!(currentSlope > 0.0)) {
                break;
            }
            const double newtonTrial = currentTemperature - currentResidual / currentSlope;
            if (!std::isfinite(newtonTrial) || newtonTrial < 1.0 || newtonTrial >= 1.0e6 ||
                newtonTrial == currentTemperature) {
                break;
            }
            double trialResidual = 0.0;
            double trialSlope = 0.0;
            evaluateResidualAndDerivative(newtonTrial, trialResidual, trialSlope);
            if (std::abs(trialResidual) <= 1.0e-14 * energyScale ||
                (std::abs(newtonTrial - currentTemperature) <= 1.0e-14 * newtonTrial &&
                 std::abs(trialResidual) <= 1.0e-12 * energyScale)) {
                solvedSkinTemperature = newtonTrial;
                alreadyConverged = true;
                break;
            }
            if ((currentResidual > 0.0) ? (trialResidual < 0.0) : (trialResidual > 0.0)) {
                if (currentResidual > 0.0) {
                    lowerTemperature = newtonTrial;
                    upperTemperature = currentTemperature;
                } else {
                    lowerTemperature = currentTemperature;
                    upperTemperature = newtonTrial;
                }
                candidateTemperature = (trialSlope > 0.0) ? (newtonTrial - trialResidual / trialSlope)
                                                          : (0.5 * (lowerTemperature + upperTemperature));
                if (!std::isfinite(candidateTemperature) || candidateTemperature <= lowerTemperature ||
                    candidateTemperature >= upperTemperature) {
                    candidateTemperature = 0.5 * (lowerTemperature + upperTemperature);
                }
                bracketReady = true;
                break;
            }
            const bool madeProgress = std::abs(trialResidual) < 0.5 * std::abs(currentResidual);
            currentTemperature = newtonTrial;
            currentResidual = trialResidual;
            currentSlope = trialSlope;
            if (!madeProgress) {
                break;
            }
        }

        if (!alreadyConverged && !bracketReady) {
            if (currentResidual > 0.0) {
                upperTemperature = currentTemperature;
                const double localLower = std::max(1.0, currentTemperature - localBracketStepKelvin);
                double localLowerResidual = 0.0;
                evaluateResidualAndDerivative(localLower, localLowerResidual, unusedDerivative);
                if (localLowerResidual < 0.0) {
                    lowerTemperature = localLower;
                    bracketReady = true;
                } else if (localLower <= 1.0) {
                    solvedSkinTemperature = 1.0;
                } else {
                    upperTemperature = localLower;
                    lowerTemperature = 1.0;
                    double minimumResidual = 0.0;
                    evaluateResidualAndDerivative(lowerTemperature, minimumResidual, unusedDerivative);
                    if (minimumResidual < 0.0) {
                        bracketReady = true;
                    } else {
                        solvedSkinTemperature = 1.0;
                    }
                }
            } else {
                lowerTemperature = currentTemperature;
                const double localUpper = currentTemperature + localBracketStepKelvin;
                double localUpperResidual = 0.0;
                evaluateResidualAndDerivative(localUpper, localUpperResidual, unusedDerivative);
                if (localUpperResidual >= 0.0) {
                    upperTemperature = localUpper;
                    bracketReady = true;
                } else {
                    lowerTemperature = localUpper;
                    upperTemperature =
                        std::max({localUpper * 2.0, initialBulkTemperatureKelvin, cell.substrateTemperatureKelvin,
                                  spaceTemperatureKelvin, cell.liquidusTemperatureKelvin, 2000.0});
                    double upperResidual = 0.0;
                    evaluateResidualAndDerivative(upperTemperature, upperResidual, unusedDerivative);
                    while (upperResidual < 0.0 && upperTemperature < 1.0e6) {
                        upperTemperature *= 2.0;
                        evaluateResidualAndDerivative(upperTemperature, upperResidual, unusedDerivative);
                    }
                    bracketReady = true;
                }
            }
            if (bracketReady) {
                candidateTemperature = (currentSlope > 0.0) ? (currentTemperature - currentResidual / currentSlope)
                                                            : (0.5 * (lowerTemperature + upperTemperature));
                if (!std::isfinite(candidateTemperature) || candidateTemperature <= lowerTemperature ||
                    candidateTemperature >= upperTemperature) {
                    candidateTemperature = 0.5 * (lowerTemperature + upperTemperature);
                }
            }
        }

        if (!alreadyConverged && bracketReady) {
            solvedSkinTemperature = candidateTemperature;
            for (int iteration = 0; iteration < 40; ++iteration) {
                double residualValue = 0.0;
                double slopeValue = 0.0;
                evaluateResidualAndDerivative(solvedSkinTemperature, residualValue, slopeValue);
                (residualValue < 0.0 ? lowerTemperature : upperTemperature) = solvedSkinTemperature;
                if (std::abs(residualValue) <= 1.0e-14 * energyScale ||
                    (upperTemperature - lowerTemperature) <= 1.0e-14 * solvedSkinTemperature) {
                    break;
                }
                double nextTemperature = (slopeValue > 0.0) ? (solvedSkinTemperature - residualValue / slopeValue)
                                                            : (0.5 * (lowerTemperature + upperTemperature));
                if (!std::isfinite(nextTemperature) || nextTemperature <= lowerTemperature ||
                    nextTemperature >= upperTemperature) {
                    nextTemperature = 0.5 * (lowerTemperature + upperTemperature);
                }
                solvedSkinTemperature = nextTemperature;
            }
        }
    }

    const BulkGivenSkinSolution finalBulkSolution = solveBulkTemperatureGivenSkinFast(branches, solvedSkinTemperature);
    return CoupledTwoLayerThermalResult{
        .bulkTemperatureKelvin = finalBulkSolution.bulkTemperatureKelvin,
        .skinTemperatureKelvin = std::max(1.0, solvedSkinTemperature),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
