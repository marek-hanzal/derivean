#pragma once

#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal {

// Minimum physical radiative target temperature guard [K] when signed downwelling + conductive forcing is non-positive.
inline constexpr double minimumRadiativeSkinTemperatureKelvin = 1.0e-6;

// Gough (1981) standard solar model luminosity evolution S(t) = S_0 / [1 + 0.4 * (1 - t / t_present)].
[[nodiscard]] inline double solarConstantAtElapsedSeconds(double presentSolarConstantWattsPerSquareMeter,
                                                          double elapsedSeconds) noexcept {
    return astronomy::evaluateGoughSolarConstantAtElapsedSeconds(presentSolarConstantWattsPerSquareMeter,
                                                                 elapsedSeconds);
}

// Annual-mean obliquity insolation latitude factor f(sin(phi)) = 1 + s_2 * P_2(sin(phi)), s_2 = -0.477
// (North 1975; Earth 23.44 deg obliquity). Exact spherical integral is 1.0 (equator ~1.24x, poles ~0.52x).
[[nodiscard]] inline double annualMeanLatitudeInsolationFactor(double sineLatitude) noexcept {
    constexpr double secondLegendreCoefficient = -0.477;
    const double clampedSine = std::clamp(sineLatitude, -1.0, 1.0);
    const double secondLegendrePolynomial = 0.5 * (3.0 * clampedSine * clampedSine - 1.0);
    return std::max(0.05, 1.0 + secondLegendreCoefficient * secondLegendrePolynomial);
}

// Effective outgoing longwave emissivity from precomputed atmospheric infrared surface transmission exp(-tau_IR).
[[nodiscard]] inline double computeColumnEffectiveRadiativeEmissivityFromTransmission(
    double bareEmissivity, double surfaceInfraredTransmission, double localGreenhouseBlanketingFactor,
    bool atmosphereActive) noexcept {
    if (!atmosphereActive) {
        return bareEmissivity;
    }
    const double radiatingEmissivity =
        bareEmissivity * surfaceInfraredTransmission +
        columnAtmosphere::atmosphericPhotosphereReferenceEmissivity * (1.0 - surfaceInfraredTransmission);
    return std::max(1.0e-5, radiatingEmissivity / std::max(localGreenhouseBlanketingFactor, 1.0));
}

// Effective outgoing longwave emissivity after photosphere optical-depth blending and local greenhouse blanketing.
[[nodiscard]] inline double computeColumnEffectiveRadiativeEmissivity(double bareEmissivity,
                                                                      double atmosphericInfraredOpticalDepth,
                                                                      double localGreenhouseBlanketingFactor,
                                                                      bool atmosphereActive) noexcept {
    if (!atmosphereActive) {
        return bareEmissivity;
    }
    const double surfaceInfraredTransmission =
        std::exp(-std::min(std::max(atmosphericInfraredOpticalDepth, 0.0), 80.0));
    return computeColumnEffectiveRadiativeEmissivityFromTransmission(bareEmissivity, surfaceInfraredTransmission,
                                                                     localGreenhouseBlanketingFactor, true);
}

// Local absorbed solar flux [W/m^2] preserving exact global absorbed solar power even when the global albedo cap binds.
[[nodiscard]] inline double computeColumnAbsorbedSolarFluxWattsPerSquareMeter(
    double solarConstantWattsPerSquareMeter, double rawLatitudeFactor, double bareBondAlbedo,
    double atmosphericShortwaveAlbedo, double meanBareBondAlbedo, double globalEffectiveBondAlbedo,
    bool atmosphereActive) noexcept {
    const double localShortwaveAbsorption =
        atmosphereActive ? ((1.0 - bareBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo)) : (1.0 - bareBondAlbedo);
    const double globalUnclampedAbsorption = atmosphereActive
                                                 ? ((1.0 - meanBareBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo))
                                                 : (1.0 - meanBareBondAlbedo);
    const double meanAbsorbedFraction =
        atmosphereActive ? std::max(0.0, 1.0 - globalEffectiveBondAlbedo) : std::max(0.0, 1.0 - meanBareBondAlbedo);
    const double globalClampScale = (atmosphereActive && globalUnclampedAbsorption > 1.0e-12)
                                        ? (meanAbsorbedFraction / globalUnclampedAbsorption)
                                        : 1.0;
    return 0.25 * solarConstantWattsPerSquareMeter * localShortwaveAbsorption * globalClampScale * rawLatitudeFactor;
}

// Exact positive root of surface radiative-conductive balance:
//   emissivity * sigma * T^4 + conductance * T = signedDownwellingFlux + conductance * interiorTemperature
// Preserves negative lateral export fluxes (downwellingFlux = solar + lateral + space) before combining with crust
// conduction; strictly monotonic and convex in T > 0, converging to < 1e-13 relative accuracy in <= 16 Newton
// iterations (1-2 iterations when warm-started from a prior outer Newton iterate).
[[nodiscard]] inline double solveSurfaceSkinTemperatureKelvin(double interiorTemperatureKelvin,
                                                              double thermalConductanceWattsPerSquareMeterKelvin,
                                                              double signedDownwellingFluxWattsPerSquareMeter,
                                                              double emissivity,
                                                              double initialTemperatureGuessKelvin = 0.0) noexcept {
    constexpr double sigma = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double radiationFactor = std::max(emissivity, 1.0e-6) * sigma;
    const double conductance = std::max(thermalConductanceWattsPerSquareMeterKelvin, 0.0);
    const double rightHandSide =
        signedDownwellingFluxWattsPerSquareMeter + conductance * std::max(interiorTemperatureKelvin, 0.0);
    if (!(rightHandSide > 0.0)) {
        return minimumRadiativeSkinTemperatureKelvin;
    }

    double temperatureKelvin = 0.0;
    bool usedWarmStart = false;
    if (initialTemperatureGuessKelvin > minimumRadiativeSkinTemperatureKelvin &&
        initialTemperatureGuessKelvin <= 1.0e5) {
        temperatureKelvin = initialTemperatureGuessKelvin;
        usedWarmStart = true;
    } else {
        const double radiativeUpperBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
        temperatureKelvin =
            conductance > 0.0 ? std::min(radiativeUpperBound, rightHandSide / conductance) : radiativeUpperBound;
        temperatureKelvin = std::max(temperatureKelvin, minimumRadiativeSkinTemperatureKelvin);
    }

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
        double nextTemperature =
            std::max({minimumRadiativeSkinTemperatureKelvin, 0.5 * temperatureKelvin, temperatureKelvin - step});
        if (usedWarmStart && iteration == 0 && nextTemperature > 2.0 * temperatureKelvin) {
            const double radiativeUpperBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
            nextTemperature =
                conductance > 0.0 ? std::min(radiativeUpperBound, rightHandSide / conductance) : radiativeUpperBound;
            nextTemperature = std::max(nextTemperature, minimumRadiativeSkinTemperatureKelvin);
        }
        if (std::abs(nextTemperature - temperatureKelvin) <= 1.0e-12 * std::max(1.0, nextTemperature)) {
            return nextTemperature;
        }
        temperatureKelvin = nextTemperature;
    }
    return temperatureKelvin;
}

} // namespace derivean::simulation::columnThermal
