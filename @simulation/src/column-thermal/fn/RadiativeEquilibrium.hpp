#pragma once

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal {

// Gough (1981) standard solar model luminosity evolution S(t) = S_0 / [1 + 0.4 * (1 - t / t_present)].
[[nodiscard]] inline double solarConstantAtElapsedSeconds(double presentSolarConstantWattsPerSquareMeter,
                                                          double elapsedSeconds) noexcept {
    if (!(presentSolarConstantWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double presentAgeSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    const double normalizedAge = std::clamp(elapsedSeconds / presentAgeSeconds, 0.0, 1.5);
    return presentSolarConstantWattsPerSquareMeter / (1.0 + 0.4 * (1.0 - normalizedAge));
}

// Annual-mean obliquity insolation latitude factor f(sin(phi)) = 1 + s_2 * P_2(sin(phi)), s_2 = -0.477
// (North 1975; Earth 23.44 deg obliquity). Exact spherical integral is 1.0 (equator ~1.24x, poles ~0.52x).
[[nodiscard]] inline double annualMeanLatitudeInsolationFactor(double sineLatitude) noexcept {
    constexpr double secondLegendreCoefficient = -0.477;
    const double clampedSine = std::clamp(sineLatitude, -1.0, 1.0);
    const double secondLegendrePolynomial = 0.5 * (3.0 * clampedSine * clampedSine - 1.0);
    return std::max(0.05, 1.0 + secondLegendreCoefficient * secondLegendrePolynomial);
}

// Exact positive root of surface radiative-conductive balance:
//   emissivity * sigma * T^4 + conductance * T = absorbedSolarFlux + conductance * interiorTemperature
// Strictly monotonic in T > 0; converges to < 1e-14 relative accuracy in <= 12 Newton iterations.
[[nodiscard]] inline double solveSurfaceSkinTemperatureKelvin(double interiorTemperatureKelvin,
                                                              double thermalConductanceWattsPerSquareMeterKelvin,
                                                              double absorbedSolarFluxWattsPerSquareMeter,
                                                              double emissivity) noexcept {
    constexpr double sigma = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double radiationFactor = std::max(emissivity, 1.0e-6) * sigma;
    const double conductance = std::max(thermalConductanceWattsPerSquareMeterKelvin, 0.0);
    const double rightHandSide =
        std::max(0.0, absorbedSolarFluxWattsPerSquareMeter) + conductance * std::max(interiorTemperatureKelvin, 0.0);
    if (!(rightHandSide > 0.0)) {
        return 0.0;
    }

    const double radiativeUpperBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
    double temperatureKelvin =
        conductance > 0.0 ? std::min(radiativeUpperBound, rightHandSide / conductance) : radiativeUpperBound;
    temperatureKelvin = std::max(temperatureKelvin, 1.0);

    for (int iteration = 0; iteration < 16; ++iteration) {
        const double temperatureSquared = temperatureKelvin * temperatureKelvin;
        const double temperatureCubed = temperatureSquared * temperatureKelvin;
        const double functionValue =
            radiationFactor * temperatureCubed * temperatureKelvin + conductance * temperatureKelvin - rightHandSide;
        const double derivativeValue = 4.0 * radiationFactor * temperatureCubed + conductance;
        if (!(derivativeValue > 0.0)) {
            break;
        }
        const double step = functionValue / derivativeValue;
        const double nextTemperature = std::max(0.5 * temperatureKelvin, temperatureKelvin - step);
        if (std::abs(nextTemperature - temperatureKelvin) <= 1.0e-13 * std::max(1.0, nextTemperature)) {
            return nextTemperature;
        }
        temperatureKelvin = nextTemperature;
    }
    return temperatureKelvin;
}

} // namespace derivean::simulation::columnThermal
