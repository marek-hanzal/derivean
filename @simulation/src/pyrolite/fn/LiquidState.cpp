#include "pyrolite/fn/LiquidState.hpp"

#include "interior/fn/MantleThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::pyrolite {
namespace {

using namespace interior;

// Bracket the compressed branch throughout the supported pressure and temperature range.
// The endpoints are numerical search bounds, never assigned to out-of-domain states.
constexpr double lowerDensity = 1550.;
constexpr double upperDensity = 6000.;

constexpr double maximumPressurePascals = 140.e9;
constexpr double referenceDensity = coolerMelt.densityKilogramsPerCubicMeter;
constexpr double referenceTemperature = coolerMelt.temperatureKelvin;

bool supportedTemperature(double temperature) noexcept {
    return temperature >= minimumLiquidTemperatureKelvin && temperature <= maximumLiquidTemperatureKelvin;
}

// Integral of P d(density)/density² for a single BM3 isotherm, relative to its unloaded liquid.
double strainEnergy(const MeltIsotherm& isotherm, double density) noexcept {
    const double compression = std::cbrt(density / isotherm.densityKilogramsPerCubicMeter);
    const double strain = compression * compression - 1.;
    return 9. / 16. * isotherm.bulkModulusPascals / isotherm.densityKilogramsPerCubicMeter * strain * strain *
           (2. + (isotherm.pressureSlope - 4.) * strain);
}

// Linear pressure in T makes the density contribution to internal energy independent of T.
// The entropy term is minus the slope of the same Helmholtz potential.
std::pair<double, double> compressionTerms(double density) noexcept {
    const double cooler = strainEnergy(coolerMelt, density) - strainEnergy(coolerMelt, referenceDensity);
    const double hotter = strainEnergy(hotterMelt, density) - strainEnergy(hotterMelt, referenceDensity);
    const double entropy = (cooler - hotter) / meltIntervalKelvin;
    return {cooler + referenceTemperature * entropy, entropy};
}

// A round trip through specific volume and energy perturbs log density by a few ulps.
// Use dP/dln(rho) to distinguish that error from genuine tension or overpressure.
double pressureRoundoff(const MeltProperties& properties) noexcept {
    return 32. * std::numeric_limits<double>::epsilon() * properties.isothermalBulkModulusPascals;
}

std::optional<LiquidState> stateAt(double density, double temperature, std::pair<double, double> compression,
                                   MeltProperties properties) noexcept {
    if (!(properties.isothermalBulkModulusPascals > 0.)) {
        return {};
    }
    const double energy =
        compression.first + constantVolumeHeatCapacityJoulesPerKilogramKelvin * (temperature - referenceTemperature);
    const double entropy = compression.second + constantVolumeHeatCapacityJoulesPerKilogramKelvin *
                                                    std::log(temperature / referenceTemperature);
    return LiquidState{density,
                       temperature,
                       energy,
                       entropy,
                       energy + properties.pressurePascals / density,
                       properties,
                       extrapolatedThermalPressure(temperature)};
}

} // namespace

bool extrapolatedThermalPressure(double temperatureKelvin) noexcept {
    return temperatureKelvin < coolerMelt.temperatureKelvin || temperatureKelvin > hotterMelt.temperatureKelvin;
}

std::optional<double> meltDensityKilogramsPerCubicMeter(double pressurePascals, double temperatureKelvin,
                                                        double previousDensity) noexcept {
    if (!(pressurePascals >= 0. && pressurePascals <= maximumPressurePascals &&
          supportedTemperature(temperatureKelvin))) {
        return {};
    }
    double lower = lowerDensity;
    double upper = upperDensity;
    double density =
        previousDensity >= lower && previousDensity <= upper ? previousDensity : std::midpoint(lower, upper);
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        auto properties = evaluateMelt(density, temperatureKelvin);
        const double residual = properties.pressurePascals - pressurePascals;
        const double modulus = properties.isothermalBulkModulusPascals;
        if (!(std::isfinite(modulus) && std::isfinite(residual))) {
            return {};
        }
        if (modulus > 0. && std::abs(residual) <= .25 * pressureRoundoff(properties)) {
            return density;
        }
        if (residual < 0.) {
            lower = density;
        } else {
            upper = density;
        }
        // A trial on the dilute, unstable side has pressure below the
        // target. Bisect back toward compression before taking Newton steps.
        if (modulus <= 0.) {
            density = std::midpoint(lower, upper);
            continue;
        }
        const double candidate = density - density * residual / modulus;
        density = candidate > lower && candidate < upper ? candidate : std::midpoint(lower, upper);
    }
    return {};
}

std::optional<LiquidState> liquidAtPressureTemperature(double pressurePascals, double temperatureKelvin) noexcept {
    const auto density = meltDensityKilogramsPerCubicMeter(pressurePascals, temperatureKelvin);
    if (!density) {
        return {};
    }
    auto properties = evaluateMelt(*density, temperatureKelvin);
    properties.pressurePascals = pressurePascals;
    return stateAt(*density, temperatureKelvin, compressionTerms(*density), properties);
}

std::optional<LiquidState> liquidAtVolumeEnergy(double massKilograms, double volumeCubicMeters,
                                                double relativeInternalEnergyJoules) noexcept {
    if (!(massKilograms > 0. && volumeCubicMeters > 0.)) {
        return {};
    }
    const double density = massKilograms / volumeCubicMeters;
    if (!(density >= lowerDensity && density <= upperDensity)) {
        return {};
    }
    const auto compression = compressionTerms(density);
    double temperature = referenceTemperature + (relativeInternalEnergyJoules / massKilograms - compression.first) /
                                                    constantVolumeHeatCapacityJoulesPerKilogramKelvin;
    constexpr double roundoffKelvin = 32. * std::numeric_limits<double>::epsilon() * maximumLiquidTemperatureKelvin;
    if (!(temperature >= minimumLiquidTemperatureKelvin - roundoffKelvin &&
          temperature <= maximumLiquidTemperatureKelvin + roundoffKelvin)) {
        return {};
    }
    temperature = std::clamp(temperature, minimumLiquidTemperatureKelvin, maximumLiquidTemperatureKelvin);
    auto properties = evaluateMelt(density, temperature);
    const double roundoffPascals = pressureRoundoff(properties);
    if (!(properties.pressurePascals >= -roundoffPascals &&
          properties.pressurePascals <= maximumPressurePascals + roundoffPascals)) {
        return {};
    }
    properties.pressurePascals = std::clamp(properties.pressurePascals, 0., maximumPressurePascals);
    return stateAt(density, temperature, compression, properties);
}

} // namespace derivean::simulation::pyrolite
