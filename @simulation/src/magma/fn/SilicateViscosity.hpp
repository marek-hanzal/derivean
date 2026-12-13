#pragma once

#include "magma/schema/MeltingInterval.hpp"
#include "magma/schema/SilicateReading.hpp"
#include "magma/schema/SilicateViscosity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::magma {

// Karki & Stixrude (2010), figure 2. Dry MgSiO3 liquid, pressure in GPa.
// Use the liquid endmember at the local liquidus in a crystal-bearing mixture.
[[nodiscard]] inline double liquidLogViscosity(double pressurePascals, double liquidTemperatureKelvin) noexcept {
    const double pressure = pressurePascals * 1.0e-9;
    return -7.75 + pressure * (0.005 - 0.00015 * pressure) +
           (5000.0 + pressure * (135.0 + 0.23 * pressure)) / (liquidTemperatureKelvin - 1000.0);
}

// Bower, Sanan & Wolf (2018), equations 14–15 and table 2. The log
// interpolation is independent of base. Use the pressure-dependent liquid above.
[[nodiscard]] inline double dynamicViscosityPascalSeconds(double meltFraction, double liquidLogarithm) noexcept {
    const double liquidWeight = 0.5 * (1.0 + std::tanh((meltFraction - 0.4) / 0.15));
    return std::exp(std::lerp(std::log(1.0e21), liquidLogarithm, liquidWeight));
}

// Evaluate after volume closure. In a partially molten parcel the liquid
// endpoint describes the same material at complete melting. Its temperature
// does not replace the parcel temperature or alter the phase balance.
[[nodiscard]] inline SilicateViscosity silicateViscosity(double pressurePascals, const SilicateReading& phase,
                                                         MeltingInterval interval) noexcept {
    const double liquidTemperature = std::max(interval.liquidusKelvin, phase.temperatureKelvin);
    const double logarithm = liquidLogViscosity(pressurePascals, liquidTemperature);
    return {dynamicViscosityPascalSeconds(phase.meltFraction, logarithm),
            liquidTemperature < 3000. || liquidTemperature > 6000. || pressurePascals > 135.e9};
}

} // namespace derivean::simulation::magma
