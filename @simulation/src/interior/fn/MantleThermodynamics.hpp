#pragma once

#include "interior/schema/MeltIsotherm.hpp"
#include "interior/schema/MeltProperties.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::interior {

// Constant-volume liquid proxy. Thomas & Asimow (2013), tables 3–4.
// See docs/architecture.md, Mantle reference state, for the reduction and limits.
inline constexpr double constantVolumeHeatCapacityJoulesPerKilogramKelvin = 1700.0;

// Third-order Birch–Murnaghan pressure and its logarithmic density derivative.
[[nodiscard]] inline std::pair<double, double> evaluateIsotherm(double densityRatio, double modulusPascals,
                                                                double pressureSlope) noexcept {
    const double compression = std::cbrt(densityRatio);
    const double squared = compression * compression;
    const double strain = squared - 1.0;
    const double correction = 0.75 * (pressureSlope - 4.0) * strain;
    const double scale = 1.5 * modulusPascals * squared * densityRatio;
    const double pressure = scale * strain * (1.0 + correction);
    const double modulus = (5.0 * pressure + 2.0 * scale * squared * (1.0 + 2.0 * correction)) / 3.0;
    return {pressure, modulus};
}

// Caracas (2024), table 2, molten pyrolite. Linear thermal pressure at
// fixed volume is a local approximation, including deep hot extrapolation.
inline constexpr MeltIsotherm coolerMelt{3500., 2150., 12.01e9, 5.69};
inline constexpr MeltIsotherm hotterMelt{5000., 1740., 6.52e9, 5.48};
inline constexpr double meltIntervalKelvin = hotterMelt.temperatureKelvin - coolerMelt.temperatureKelvin;

[[nodiscard]] inline MeltProperties evaluateMelt(double densityKilogramsPerCubicMeter,
                                                 double temperatureKelvin) noexcept {
    const auto [lowerPressure, lowerModulus] =
        evaluateIsotherm(densityKilogramsPerCubicMeter / coolerMelt.densityKilogramsPerCubicMeter,
                         coolerMelt.bulkModulusPascals, coolerMelt.pressureSlope);
    const auto [upperPressure, upperModulus] =
        evaluateIsotherm(densityKilogramsPerCubicMeter / hotterMelt.densityKilogramsPerCubicMeter,
                         hotterMelt.bulkModulusPascals, hotterMelt.pressureSlope);
    const double derivative = (upperPressure - lowerPressure) / meltIntervalKelvin;
    const double interval = (temperatureKelvin - coolerMelt.temperatureKelvin) / meltIntervalKelvin;
    const double pressure = lowerPressure + interval * (upperPressure - lowerPressure);
    const double modulus = lowerModulus + interval * (upperModulus - lowerModulus);
    const double expansion = derivative / modulus;
    const double heatCapacity = constantVolumeHeatCapacityJoulesPerKilogramKelvin +
                                temperatureKelvin * expansion * derivative / densityKilogramsPerCubicMeter;
    return {pressure,     modulus,
            derivative,   modulus * heatCapacity / constantVolumeHeatCapacityJoulesPerKilogramKelvin,
            heatCapacity, expansion};
}

} // namespace derivean::simulation::interior
