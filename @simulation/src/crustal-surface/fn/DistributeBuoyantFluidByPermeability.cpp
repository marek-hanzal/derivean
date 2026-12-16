#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Continuous local crustal hydraulic permeability weights:
// k_i = k_base + k_damage * D_i^2 + k_strain * (strainRate_i / (strainRate_i + strainRateReference)).
// Undamaged columns receive uniform area-weighted fluid delivery; continuous tectonic damage/strain
// belts concentrate fluid smoothly across adjacent mantle columns without column-scale artifacts.
constexpr double baselinePermeabilityFactor = 0.05;
constexpr double damagePermeabilityFactor = 1.0;
constexpr double strainRatePermeabilityFactor = 0.5;
constexpr double referenceTectonicStrainRatePerSecond = 1.0e-15;

} // namespace

double computeFourthPowerValue(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

double computeFluidLiquidFraction(double temperatureKelvin, double solidusTemperatureKelvin,
                                  double liquidusTemperatureKelvin) noexcept {
    if (liquidusTemperatureKelvin > solidusTemperatureKelvin) {
        return std::clamp((temperatureKelvin - solidusTemperatureKelvin) /
                              (liquidusTemperatureKelvin - solidusTemperatureKelvin),
                          0.0, 1.0);
    }
    return temperatureKelvin > solidusTemperatureKelvin ? 1.0 : 0.0;
}

double coolSurfaceFluidRadiatively(double initialTemperatureKelvin, double ambientTemperatureKelvin,
                                   double thicknessMeters, double densityKilogramsPerCubicMeter,
                                   double specificHeatJoulesPerKilogramKelvin, double emissivity,
                                   double exposedCrustFraction, double durationSeconds) noexcept {
    if (!(initialTemperatureKelvin > ambientTemperatureKelvin) || !(durationSeconds > 0.0)) {
        return std::max(initialTemperatureKelvin, ambientTemperatureKelvin);
    }
    const double heatCapacityPerSquareMeter = std::max(
        densityKilogramsPerCubicMeter * specificHeatJoulesPerKilogramKelvin * std::max(thicknessMeters, 1.0e-3), 1.0);
    const double radiationCoefficient =
        std::max(emissivity * exposedCrustFraction, 1.0e-3) * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    double temperature = initialTemperatureKelvin;
    const double ambientFourth = computeFourthPowerValue(ambientTemperatureKelvin);
    const double substepSeconds = durationSeconds * 0.25;
    for (int step = 0; step < 4; ++step) {
        const double excessFourth = std::max(0.0, computeFourthPowerValue(temperature) - ambientFourth);
        if (!(excessFourth > 0.0)) {
            return ambientTemperatureKelvin;
        }
        const double coolingRate = (radiationCoefficient * excessFourth) / heatCapacityPerSquareMeter;
        const double temperatureGap = temperature - ambientTemperatureKelvin;
        const double decayRatio = (coolingRate * substepSeconds) / std::max(temperatureGap, 1.0);
        temperature = ambientTemperatureKelvin + temperatureGap / (1.0 + decayRatio);
    }
    return std::max(temperature, ambientTemperatureKelvin);
}

SurfaceFluidPermeabilityDistribution distributeBuoyantFluidByPermeability(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const std::uint32_t> childCells,
    const CrustalSurfaceState& state) {
    SurfaceFluidPermeabilityDistribution distribution{};
    if (childCells.empty()) {
        return distribution;
    }

    distribution.sourceCells.reserve(childCells.size());
    distribution.sourceWeights.reserve(childCells.size());
    double totalWeight = 0.0;

    for (const std::uint32_t cellIndex : childCells) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(solidAngle > 0.0)) {
            continue;
        }
        const double damage = std::clamp(static_cast<double>(state.plasticDamage[cellIndex]), 0.0, 1.0);
        const double strainRate = std::max(static_cast<double>(state.strainRateInvariantPerSecond[cellIndex]), 0.0);
        const double normalizedStrainRate = strainRate / (strainRate + referenceTectonicStrainRatePerSecond);
        const double hydraulicPermeability = baselinePermeabilityFactor + damagePermeabilityFactor * damage * damage +
                                             strainRatePermeabilityFactor * normalizedStrainRate;
        const double weightedPermeability = hydraulicPermeability * solidAngle;
        distribution.sourceCells.push_back(cellIndex);
        distribution.sourceWeights.push_back(weightedPermeability);
        totalWeight += weightedPermeability;
    }

    if (totalWeight > 0.0) {
        for (double& weight : distribution.sourceWeights) {
            weight /= totalWeight;
        }
    } else if (!distribution.sourceWeights.empty()) {
        const double uniformWeight = 1.0 / static_cast<double>(distribution.sourceWeights.size());
        std::ranges::fill(distribution.sourceWeights, uniformWeight);
    }
    return distribution;
}

} // namespace derivean::simulation::crustalSurface
