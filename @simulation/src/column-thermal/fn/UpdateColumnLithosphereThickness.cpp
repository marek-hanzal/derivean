#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnThermal {

double computeEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole;
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 500.0);
    const double exponent =
        std::clamp((activationEnergy / (3.0 * gasConstant)) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceConvectingMantleTemperatureKelvin)),
                   -2.5, 1.5);
    return std::clamp(referenceEquilibriumLithosphereThicknessMeters * std::exp(exponent),
                      minimumEquilibriumLithosphereThicknessMeters, planetColumns::maximumLithosphereThicknessMeters);
}

double advanceLithosphereThicknessMetersSmoothWithMobility(double currentThicknessMeters,
                                                           double equilibriumThicknessMeters, double mobility,
                                                           double durationSeconds) noexcept {
    const double solidWeight = 1.0 - mobility;
    const double minimumSquared =
        planetColumns::minimumLithosphereThicknessMeters * planetColumns::minimumLithosphereThicknessMeters;
    const double equilibriumSquared = equilibriumThicknessMeters * equilibriumThicknessMeters;
    const double solidRatePerSecond =
        (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond) / std::max(equilibriumSquared, 1.0);
    const double moltenRatePerSecond = 1.0 / moltenLithosphereErosionTimescaleSeconds;

    const double totalRate = solidWeight * solidRatePerSecond + mobility * moltenRatePerSecond;
    const double targetSquared = totalRate > 0.0 ? ((solidWeight * solidRatePerSecond * equilibriumSquared +
                                                     mobility * moltenRatePerSecond * minimumSquared) /
                                                    totalRate)
                                                 : equilibriumSquared;
    const double decayFactor = std::exp(-totalRate * std::max(durationSeconds, 0.0));
    const double nextSquared =
        targetSquared + (currentThicknessMeters * currentThicknessMeters - targetSquared) * decayFactor;
    return std::clamp(std::sqrt(std::max(nextSquared, minimumSquared)),
                      planetColumns::minimumLithosphereThicknessMeters,
                      planetColumns::maximumLithosphereThicknessMeters);
}

double advanceLithosphereThicknessMetersSmooth(double currentThicknessMeters, double equilibriumThicknessMeters,
                                               double liquidFraction, double durationSeconds) noexcept {
    return advanceLithosphereThicknessMetersSmoothWithMobility(
        currentThicknessMeters, equilibriumThicknessMeters, smoothMeltMobilityFactor(liquidFraction), durationSeconds);
}

} // namespace derivean::simulation::columnThermal
