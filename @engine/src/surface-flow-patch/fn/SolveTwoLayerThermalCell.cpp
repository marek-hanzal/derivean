#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "surface-flow-patch/fn/EvaluateTwoLayerThermalResidual.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

CoupledTwoLayerThermalResult solveCoupledTwoLayerCellTemperatures(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double bulkMassKilograms, double skinMassKilograms,
    double areaSquareMeters, double substepSeconds, double bulkInitialEnergyJoules, double skinInitialEnergyJoules,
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
    const TwoLayerThermalCellSystem system{
        .specificHeat = baseSpecificHeat,
        .latentHeat = latentHeat,
        .solidusTemperature = solidusTemperature,
        .liquidusTemperature = liquidusTemperature,
        .mushBandWidthKelvin = mushBandWidthKelvin,
        .latentCapacitySlope = latentCapacitySlope,
        .bulkMassKilograms = bulkMassKilograms,
        .skinMassKilograms = skinMassKilograms,
        .bulkConstantRightHandSideJoules = bulkConstantRightHandSide,
        .exchangeConductanceJoulesPerKelvin = exchangeConductanceEnergy,
        .radiationCoefficientJoulesPerKelvinFourth = radiationCoefficient,
        .skinConstantSourceEnergyJoules = skinConstantSourceEnergy,
        .baseSlope = baseSlope,
        .solidusRightHandSide = baseSlope * solidusTemperature,
        .liquidusRightHandSide = baseSlope * liquidusTemperature + bulkMassKilograms * latentHeat,
        .mushSlope = bulkMassKilograms * (baseSpecificHeat + latentCapacitySlope) + totalBulkLinearConductance,
        .hasMushBand = hasMushBand,
    };

    const double energyScale = std::max(std::abs(skinConstantSourceEnergy), 1.0);
    const double initialTemperature = std::max(1.0, initialSkinTemperatureKelvin);
    double initialResidual = 0.0;
    double initialSlope = 0.0;
    evaluateTwoLayerSkinResidualAndDerivative(system, initialTemperature, initialResidual, initialSlope);

    double solvedSkinTemperature = initialTemperature;
    if (std::abs(initialResidual) > 1.0e-14 * energyScale) {
        double lowerTemperature = 1.0;
        double upperTemperature = initialTemperature;
        double candidateTemperature = initialTemperature;
        bool bracketReady = false;
        bool alreadyConverged = false;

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
            evaluateTwoLayerSkinResidualAndDerivative(system, newtonTrial, trialResidual, trialSlope);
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
                candidateTemperature = selectSafeguardedNewtonTemperature(newtonTrial, trialResidual, trialSlope,
                                                                          lowerTemperature, upperTemperature);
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

        if (!alreadyConverged) {
            solvedSkinTemperature = solveBracketedTwoLayerSkinTemperature(
                system, energyScale, currentTemperature, currentResidual, currentSlope, lowerTemperature,
                upperTemperature, candidateTemperature, bracketReady, initialBulkTemperatureKelvin,
                cell.substrateTemperatureKelvin, spaceTemperatureKelvin);
        }
    }

    double finalBulkTemperatureKelvin = 0.0;
    double unusedBulkDerivative = 0.0;
    solveBulkTemperatureGivenSkinFast(system, solvedSkinTemperature, finalBulkTemperatureKelvin, unusedBulkDerivative);
    return CoupledTwoLayerThermalResult{
        .bulkTemperatureKelvin = finalBulkTemperatureKelvin,
        .skinTemperatureKelvin = std::max(1.0, solvedSkinTemperature),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
