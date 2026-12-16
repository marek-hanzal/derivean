#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

struct BulkGivenSkinSolution {
    double bulkTemperatureKelvin = 0.0;
    double derivativeWithRespectToSkin = 0.0;
};

// Exact closed-form inverse of M_bulk * u(T_bulk) + K_bulk * T_bulk = R_bulk(T_skin) across the three
// piecewise-linear enthalpy branches (solid, crystallizing mush, liquid).
[[nodiscard]] BulkGivenSkinSolution solveBulkTemperatureGivenSkin(const SurfaceFlowCellState& cell,
                                                                  double bulkMassKilograms,
                                                                  double bulkConstantRightHandSideJoules,
                                                                  double totalLinearConductanceJoulesPerKelvin,
                                                                  double exchangeConductanceJoulesPerKelvin,
                                                                  double skinTemperatureKelvin) noexcept {
    const double specificHeat = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double latentHeat = std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram);
    const double rightHandSide =
        bulkConstantRightHandSideJoules + exchangeConductanceJoulesPerKelvin * skinTemperatureKelvin;
    const double baseSlope = bulkMassKilograms * specificHeat + totalLinearConductanceJoulesPerKelvin;
    if (!(baseSlope > 0.0)) {
        return {std::max(1.0, skinTemperatureKelvin), 0.0};
    }

    const double solidusTemperature = cell.solidusTemperatureKelvin;
    const double liquidusTemperature = cell.liquidusTemperatureKelvin;
    const double solidusRightHandSide = baseSlope * solidusTemperature;
    if (rightHandSide <= solidusRightHandSide || !(liquidusTemperature > solidusTemperature)) {
        return {std::max(1.0, rightHandSide / baseSlope), exchangeConductanceJoulesPerKelvin / baseSlope};
    }

    const double liquidusRightHandSide = baseSlope * liquidusTemperature + bulkMassKilograms * latentHeat;
    if (rightHandSide < liquidusRightHandSide) {
        const double mushHeatCapacity = specificHeat + latentHeat / (liquidusTemperature - solidusTemperature);
        const double mushSlope = bulkMassKilograms * mushHeatCapacity + totalLinearConductanceJoulesPerKelvin;
        const double temperature = solidusTemperature + (rightHandSide - solidusRightHandSide) / mushSlope;
        return {std::max(1.0, temperature), exchangeConductanceJoulesPerKelvin / mushSlope};
    }

    const double temperature = (rightHandSide - bulkMassKilograms * latentHeat) / baseSlope;
    return {std::max(1.0, temperature), exchangeConductanceJoulesPerKelvin / baseSlope};
}

} // namespace

CoupledTwoLayerThermalResult solveCoupledTwoLayerCellTemperatures(
    const SurfaceFlowCellState& cell, double bulkMassKilograms, double skinMassKilograms, double areaSquareMeters,
    double substepSeconds, double bulkInitialEnergyJoules, double skinInitialEnergyJoules,
    double exchangeConductanceWattsPerSquareMeterKelvin, double spaceTemperatureKelvin,
    double initialBulkTemperatureKelvin, double initialSkinTemperatureKelvin) noexcept {
    const double areaStep = areaSquareMeters * substepSeconds;
    const double radiationCoefficient = std::max(0.0, cell.surfaceEmissivity) *
                                        simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        areaStep;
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
    const double mushBandWidthKelvin = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
    const double latentCapacitySlope =
        mushBandWidthKelvin > 0.0 ? (std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram) / mushBandWidthKelvin)
                                  : 0.0;

    const auto evaluateResidualAndDerivative = [&](double skinTemperature, double& residualOut,
                                                   double& derivativeOut) noexcept {
        const BulkGivenSkinSolution bulkSolution =
            solveBulkTemperatureGivenSkin(cell, bulkMassKilograms, bulkConstantRightHandSide,
                                          totalBulkLinearConductance, exchangeConductanceEnergy, skinTemperature);
        const double skinInternalEnergy =
            skinMassKilograms * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, skinTemperature);
        const double skinTemperatureSquared = skinTemperature * skinTemperature;
        const double skinTemperatureCubed = skinTemperatureSquared * skinTemperature;
        residualOut = skinInternalEnergy + radiationCoefficient * (skinTemperatureCubed * skinTemperature) +
                      exchangeConductanceEnergy * (skinTemperature - bulkSolution.bulkTemperatureKelvin) -
                      skinConstantSourceEnergy;
        const bool inMushBand = mushBandWidthKelvin > 0.0 && skinTemperature >= cell.solidusTemperatureKelvin &&
                                skinTemperature <= cell.liquidusTemperatureKelvin;
        const double skinHeatCapacity = baseSpecificHeat + (inMushBand ? latentCapacitySlope : 0.0);
        derivativeOut = skinMassKilograms * skinHeatCapacity + 4.0 * radiationCoefficient * skinTemperatureCubed +
                        exchangeConductanceEnergy * (1.0 - bulkSolution.derivativeWithRespectToSkin);
    };

    double lowerTemperature = 1.0;
    double upperTemperature =
        std::max({initialSkinTemperatureKelvin, initialBulkTemperatureKelvin, cell.substrateTemperatureKelvin,
                  spaceTemperatureKelvin, cell.liquidusTemperatureKelvin, 2000.0});
    double upperResidual = 0.0;
    double unusedDerivative = 0.0;
    evaluateResidualAndDerivative(upperTemperature, upperResidual, unusedDerivative);
    while (upperResidual < 0.0 && upperTemperature < 1.0e6) {
        upperTemperature *= 2.0;
        evaluateResidualAndDerivative(upperTemperature, upperResidual, unusedDerivative);
    }

    double lowerResidual = 0.0;
    evaluateResidualAndDerivative(lowerTemperature, lowerResidual, unusedDerivative);
    double solvedSkinTemperature = lowerTemperature;
    if (lowerResidual < 0.0) {
        solvedSkinTemperature = std::clamp(initialSkinTemperatureKelvin, lowerTemperature, upperTemperature);
        const double energyScale = std::max(std::abs(skinConstantSourceEnergy), 1.0);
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

    const BulkGivenSkinSolution finalBulkSolution =
        solveBulkTemperatureGivenSkin(cell, bulkMassKilograms, bulkConstantRightHandSide, totalBulkLinearConductance,
                                      exchangeConductanceEnergy, solvedSkinTemperature);
    return CoupledTwoLayerThermalResult{
        .bulkTemperatureKelvin = finalBulkSolution.bulkTemperatureKelvin,
        .skinTemperatureKelvin = std::max(1.0, solvedSkinTemperature),
    };
}

AmbientQuiescentSkinState solveQuiescentAmbientSkinState(const LocalSurfaceFlowPatch& patch) noexcept {
    if (!patch.hasActiveMobileFlow || !(patch.localElapsedSeconds > 0.0) || patch.state.cells.empty()) {
        return {};
    }
    const bool hasEvolvedSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == patch.state.cells.size();
    SurfaceFlowCellState averageCell{};
    std::size_t wetCount = 0U;
    double meanBulkTemperatureKelvin = 0.0;
    double meanSkinTemperatureKelvin = 0.0;
    double meanDepthMeters = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (cell.mobileDepthMeters <= 0.05 || cell.liquidMassFraction <= 0.1) {
            continue;
        }
        meanBulkTemperatureKelvin += cell.temperatureKelvin;
        if (hasEvolvedSkinTemperatures) {
            meanSkinTemperatureKelvin += patch.cellSkinTemperaturesKelvin[cellIndex];
        }
        meanDepthMeters += cell.mobileDepthMeters;
        averageCell.densityKilogramsPerCubicMeter += cell.densityKilogramsPerCubicMeter;
        averageCell.specificHeatCapacityJoulesPerKilogramKelvin += cell.specificHeatCapacityJoulesPerKilogramKelvin;
        averageCell.thermalConductivityWattsPerMeterKelvin += cell.thermalConductivityWattsPerMeterKelvin;
        averageCell.latentHeatOfFusionJoulesPerKilogram += cell.latentHeatOfFusionJoulesPerKilogram;
        averageCell.solidusTemperatureKelvin += cell.solidusTemperatureKelvin;
        averageCell.liquidusTemperatureKelvin += cell.liquidusTemperatureKelvin;
        averageCell.surfaceEmissivity += cell.surfaceEmissivity;
        averageCell.surfaceAlbedo += cell.surfaceAlbedo;
        averageCell.solarIrradianceWattsPerSquareMeter += cell.solarIrradianceWattsPerSquareMeter;
        averageCell.substrateConductanceWattsPerSquareMeterKelvin += cell.substrateConductanceWattsPerSquareMeterKelvin;
        averageCell.substrateTemperatureKelvin += cell.substrateTemperatureKelvin;
        ++wetCount;
    }
    if (wetCount == 0U) {
        return {};
    }
    const double inverseCount = 1.0 / static_cast<double>(wetCount);
    meanBulkTemperatureKelvin *= inverseCount;
    meanDepthMeters *= inverseCount;
    averageCell.densityKilogramsPerCubicMeter *= inverseCount;
    averageCell.specificHeatCapacityJoulesPerKilogramKelvin *= inverseCount;
    averageCell.thermalConductivityWattsPerMeterKelvin *= inverseCount;
    averageCell.latentHeatOfFusionJoulesPerKilogram *= inverseCount;
    averageCell.solidusTemperatureKelvin *= inverseCount;
    averageCell.liquidusTemperatureKelvin *= inverseCount;
    averageCell.surfaceEmissivity *= inverseCount;
    averageCell.surfaceAlbedo *= inverseCount;
    averageCell.solarIrradianceWattsPerSquareMeter *= inverseCount;
    averageCell.substrateConductanceWattsPerSquareMeterKelvin *= inverseCount;
    averageCell.substrateTemperatureKelvin *= inverseCount;
    if (!(meanBulkTemperatureKelvin > averageCell.solidusTemperatureKelvin) ||
        !(averageCell.liquidusTemperatureKelvin > averageCell.solidusTemperatureKelvin)) {
        return {};
    }

    // Match the continuous distant ocean's ambient radiating skin to the active wet ocean's evolved mean skin
    // temperature so no spotlight temperature cliff forms at the 128 m perimeter; fall back to 0D ODE if absent.
    double skinTemperature = meanBulkTemperatureKelvin;
    if (hasEvolvedSkinTemperatures) {
        skinTemperature = meanSkinTemperatureKelvin * inverseCount;
    } else {
        const double skinThicknessMeters = computeRadiativeSkinThicknessMeters(meanDepthMeters);
        const double bulkThicknessMeters = std::max(0.0, meanDepthMeters - skinThicknessMeters);
        const double density = std::max(averageCell.densityKilogramsPerCubicMeter, 1.0);
        const double bulkMassKilograms = density * bulkThicknessMeters;
        const double skinMassKilograms = density * skinThicknessMeters;
        const double conductiveLayerMeters =
            std::max(1.0e-6, std::min(defaultRadiativeConductiveBoundaryLayerMeters, meanDepthMeters));
        const double conductiveExchange =
            std::max(0.0, averageCell.thermalConductivityWattsPerMeterKelvin) / conductiveLayerMeters;
        const double spaceTemperatureKelvin = std::max(0.0, patch.solverConfiguration.spaceTemperatureKelvin);
        double bulkTemperature = meanBulkTemperatureKelvin;
        const double totalElapsedSeconds = std::min(patch.localElapsedSeconds, 1800.0);
        const int stepCount = std::clamp(static_cast<int>(std::ceil(totalElapsedSeconds / 0.5)), 1, 120);
        const double stepSeconds = totalElapsedSeconds / static_cast<double>(stepCount);
        for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
            const double bulkEnergy =
                bulkMassKilograms * computeCellSpecificInternalEnergyJoulesPerKilogram(averageCell, bulkTemperature);
            const double skinEnergy =
                skinMassKilograms * computeCellSpecificInternalEnergyJoulesPerKilogram(averageCell, skinTemperature);
            const auto solved = solveCoupledTwoLayerCellTemperatures(
                averageCell, bulkMassKilograms, skinMassKilograms, 1.0, stepSeconds, bulkEnergy, skinEnergy,
                conductiveExchange, spaceTemperatureKelvin, bulkTemperature, skinTemperature);
            bulkTemperature = solved.bulkTemperatureKelvin;
            skinTemperature = solved.skinTemperatureKelvin;
        }
    }

    return AmbientQuiescentSkinState{
        .referenceBulkTemperatureKelvin = meanBulkTemperatureKelvin,
        .quiescentSkinTemperatureKelvin = std::clamp(skinTemperature, 1.0, meanBulkTemperatureKelvin),
        .solidusTemperatureKelvin = averageCell.solidusTemperatureKelvin,
        .liquidusTemperatureKelvin = averageCell.liquidusTemperatureKelvin,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
