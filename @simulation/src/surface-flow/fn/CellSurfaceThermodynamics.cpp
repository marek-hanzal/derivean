#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

[[nodiscard]] double evaluateEffectiveHeatCapacityJoulesPerKilogramKelvin(const SurfaceFlowCellState& cell,
                                                                          double temperatureKelvin) noexcept {
    const double baseHeatCapacity = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    if (cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin &&
        temperatureKelvin >= cell.solidusTemperatureKelvin && temperatureKelvin <= cell.liquidusTemperatureKelvin) {
        return baseHeatCapacity + std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram) /
                                      (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin);
    }
    return baseHeatCapacity;
}

} // namespace

double evaluateCellLiquidFraction(double temperatureKelvin, double solidusKelvin, double liquidusKelvin) noexcept {
    if (temperatureKelvin <= solidusKelvin) {
        return 0.0;
    }
    if (temperatureKelvin >= liquidusKelvin || !(liquidusKelvin > solidusKelvin)) {
        return 1.0;
    }
    return (temperatureKelvin - solidusKelvin) / (liquidusKelvin - solidusKelvin);
}

double computeCellSpecificInternalEnergyJoulesPerKilogram(const SurfaceFlowCellState& cell,
                                                          double temperatureKelvin) noexcept {
    const double safeTemperature = std::max(0.0, temperatureKelvin);
    const double liquidFraction =
        evaluateCellLiquidFraction(safeTemperature, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
    return std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0) * safeTemperature +
           std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram) * liquidFraction;
}

void recoverCellTemperatureAndLiquidFraction(const SurfaceFlowCellState& cell,
                                             double specificInternalEnergyJoulesPerKilogram,
                                             double& temperatureKelvinOut, double& liquidMassFractionOut) noexcept {
    const double specificHeat = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double latentHeat = std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram);
    const double energy = std::max(0.0, specificInternalEnergyJoulesPerKilogram);
    const double solidusEnergy = specificHeat * cell.solidusTemperatureKelvin;
    const double liquidusEnergy = specificHeat * cell.liquidusTemperatureKelvin + latentHeat;

    if (energy <= solidusEnergy) {
        temperatureKelvinOut = energy / specificHeat;
        liquidMassFractionOut = 0.0;
        return;
    }
    if (energy >= liquidusEnergy || !(cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin)) {
        temperatureKelvinOut = std::max(0.0, (energy - latentHeat) / specificHeat);
        liquidMassFractionOut = 1.0;
        return;
    }
    const double bandWidth = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
    const double effectiveHeatCapacity = specificHeat + latentHeat / bandWidth;
    temperatureKelvinOut = cell.solidusTemperatureKelvin + (energy - solidusEnergy) / effectiveHeatCapacity;
    liquidMassFractionOut = std::clamp((temperatureKelvinOut - cell.solidusTemperatureKelvin) / bandWidth, 0.0, 1.0);
}

double solveImplicitCellTemperatureKelvin(const SurfaceFlowCellState& cell, double thermalMassKilograms,
                                          double areaSquareMeters, double stepDurationSeconds,
                                          double targetEnergyJoules, double spaceTemperatureKelvin,
                                          double initialGuessKelvin) noexcept {
    const double radiationCoefficient = std::max(0.0, cell.surfaceEmissivity) *
                                        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        areaSquareMeters * stepDurationSeconds;
    const double conductanceCoefficient =
        std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) * areaSquareMeters * stepDurationSeconds;
    const double absorbedSolarEnergy = std::max(0.0, 1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                       std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) * areaSquareMeters *
                                       stepDurationSeconds;
    const double constantSourceEnergy = targetEnergyJoules + absorbedSolarEnergy +
                                        radiationCoefficient * fourthPower(spaceTemperatureKelvin) +
                                        conductanceCoefficient * std::max(0.0, cell.substrateTemperatureKelvin);

    const auto residual = [&](double temperature) noexcept {
        const double internalEnergy =
            thermalMassKilograms * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, temperature);
        return internalEnergy + radiationCoefficient * fourthPower(temperature) + conductanceCoefficient * temperature -
               constantSourceEnergy;
    };

    const auto derivative = [&](double temperature) noexcept {
        const double effectiveHeatCapacity = evaluateEffectiveHeatCapacityJoulesPerKilogramKelvin(cell, temperature);
        return thermalMassKilograms * effectiveHeatCapacity +
               4.0 * radiationCoefficient * temperature * temperature * temperature + conductanceCoefficient;
    };

    double lowerTemperature = 1.0;
    double upperTemperature = std::max({initialGuessKelvin, cell.substrateTemperatureKelvin, spaceTemperatureKelvin,
                                        cell.liquidusTemperatureKelvin, 2000.0});
    if (radiationCoefficient > 0.0 && constantSourceEnergy > 0.0) {
        // Since mass * u(T) + G * T >= 0, any root strictly satisfies rad * T^4 <= constantSourceEnergy.
        const double radiativeBound = std::pow(constantSourceEnergy / radiationCoefficient, 0.25) * 1.05 + 1.0;
        if (std::isfinite(radiativeBound) && radiativeBound > lowerTemperature) {
            upperTemperature = std::min(upperTemperature, radiativeBound);
        }
    }
    while (residual(upperTemperature) < 0.0 && upperTemperature < 1.0e6) {
        upperTemperature *= 2.0;
    }
    if (residual(lowerTemperature) >= 0.0) {
        return lowerTemperature;
    }

    double candidate = std::clamp(initialGuessKelvin, lowerTemperature, upperTemperature);
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double value = residual(candidate);
        if (value < 0.0) {
            lowerTemperature = candidate;
        } else {
            upperTemperature = candidate;
        }
        const double scale = std::max(std::abs(constantSourceEnergy), 1.0);
        if (std::abs(value) <= 1.0e-12 * scale || (upperTemperature - lowerTemperature) <= 1.0e-10 * candidate) {
            break;
        }
        const double slope = derivative(candidate);
        double nextCandidate =
            (slope > 0.0) ? (candidate - value / slope) : (0.5 * (lowerTemperature + upperTemperature));
        if (!std::isfinite(nextCandidate) || nextCandidate <= lowerTemperature || nextCandidate >= upperTemperature) {
            nextCandidate = 0.5 * (lowerTemperature + upperTemperature);
        }
        candidate = nextCandidate;
    }
    return std::max(candidate, 1.0);
}

void applyConservativePhaseTransfer(SurfaceFlowCellState& cell, double areaSquareMeters, double /*stepDurationSeconds*/,
                                    const SurfaceFlowConfiguration& configuration,
                                    double& netSolidifiedVolumeOut) noexcept {
    netSolidifiedVolumeOut = 0.0;
    // Drive crystal-lock solidification and remelting strictly from the component's Costa et al. (2009)
    // meltPercolationThreshold so locked crystalline mush solidifies onto the bed without arbitrary rate tuning.
    const double percolationThreshold = std::clamp(cell.meltPercolationThreshold, 1.0e-6, 0.999);
    const double totalLayerThickness = cell.mobileDepthMeters + cell.accretedBedThicknessMeters;
    if (!(totalLayerThickness > 0.0)) {
        return;
    }

    if (cell.mobileDepthMeters > 0.0 && cell.liquidMassFraction < percolationThreshold) {
        const double lockFraction =
            std::clamp((percolationThreshold - cell.liquidMassFraction) / percolationThreshold, 0.0, 1.0);
        const double targetAccretedThickness =
            std::max(cell.accretedBedThicknessMeters, lockFraction * totalLayerThickness);
        double freezeThickness =
            std::min(cell.mobileDepthMeters, targetAccretedThickness - cell.accretedBedThicknessMeters);
        if (cell.mobileDepthMeters - freezeThickness < configuration.wettingThresholdMeters) {
            freezeThickness = cell.mobileDepthMeters;
        }
        if (freezeThickness > 0.0) {
            cell.bedElevationMeters += freezeThickness;
            cell.accretedBedThicknessMeters += freezeThickness;
            cell.mobileDepthMeters = std::max(0.0, cell.mobileDepthMeters - freezeThickness);
            netSolidifiedVolumeOut = freezeThickness * areaSquareMeters;
        }
    } else if (cell.accretedBedThicknessMeters > 0.0 && cell.liquidMassFraction > percolationThreshold) {
        const double unlockFraction =
            std::clamp((cell.liquidMassFraction - percolationThreshold) / (1.0 - percolationThreshold), 0.0, 1.0);
        const double targetMobileThickness = std::max(cell.mobileDepthMeters, unlockFraction * totalLayerThickness);
        const double remeltThickness =
            std::min(cell.accretedBedThicknessMeters, targetMobileThickness - cell.mobileDepthMeters);
        if (remeltThickness > 0.0) {
            cell.bedElevationMeters -= remeltThickness;
            cell.accretedBedThicknessMeters = std::max(0.0, cell.accretedBedThicknessMeters - remeltThickness);
            cell.mobileDepthMeters += remeltThickness;
            netSolidifiedVolumeOut = -remeltThickness * areaSquareMeters;
        }
    }
}

} // namespace derivean::simulation::surfaceFlow
