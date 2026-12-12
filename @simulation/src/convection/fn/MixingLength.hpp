#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::simulation::convection {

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

// Equations 4–8. The branches meet at a viscous Reynolds number of 9/8.
// Positive driving is the excess outward acceleration per metre displaced.
[[nodiscard]] inline double mixingSpeedMetersPerSecond(double drivingPerSecondSquared, double lengthMeters,
                                                       double kinematicViscositySquareMetersPerSecond) noexcept {
    if (drivingPerSecondSquared <= 0.0) {
        return 0.0;
    }
    const double viscous = lengthMeters * lengthMeters * lengthMeters * drivingPerSecondSquared /
                           (18.0 * kinematicViscositySquareMetersPerSecond);
    const double turbulent = lengthMeters * std::sqrt(drivingPerSecondSquared) / 4.0;
    return std::min(viscous, turbulent);
}

} // namespace derivean::simulation::convection
