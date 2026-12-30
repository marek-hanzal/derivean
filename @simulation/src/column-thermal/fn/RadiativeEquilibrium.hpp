#pragma once

#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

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

namespace detail {

inline constexpr std::size_t depressedQuarticTableSegments = 256U;

// Precomputes y(t) = (1 + r) * x(r) for t = r / (1 + r) in [0, 1], where x^4 + r * x = 1.
// Smooth C^infinity bump on [0, 1] with y(0) = 1, y(1) = 1, |y''(t)| < 5 -> 256-bin linear interpolation has
// < 1e-5 relative error everywhere on r in (0, infinity), so 2 FMA Newton steps reach 53-bit machine precision.
[[nodiscard]] inline const std::array<double, depressedQuarticTableSegments + 1U>&
acquireDepressedQuarticSeedTable() noexcept {
    static const std::array<double, depressedQuarticTableSegments + 1U> table = []() noexcept {
        std::array<double, depressedQuarticTableSegments + 1U> values{};
        values[0U] = 1.0;
        values[depressedQuarticTableSegments] = 1.0;
        for (std::size_t index = 1U; index < depressedQuarticTableSegments; ++index) {
            const double coordinate = static_cast<double>(index) / static_cast<double>(depressedQuarticTableSegments);
            const double ratio = coordinate / (1.0 - coordinate);
            double root = std::min(1.0, 1.0 / ratio);
            for (int iteration = 0; iteration < 20; ++iteration) {
                const double rootSquared = root * root;
                const double rootCubed = rootSquared * root;
                const double functionValue = std::fma(rootCubed, root, std::fma(ratio, root, -1.0));
                const double derivativeValue = std::fma(4.0, rootCubed, ratio);
                root -= functionValue / derivativeValue;
            }
            values[index] = (1.0 + ratio) * root;
        }
        return values;
    }();
    return table;
}

} // namespace detail

// Exact positive root of the depressed quartic radiationFactor * T^4 + linearConductance * T = rightHandSide
// (radiationFactor > 0, linearConductance >= 0, rightHandSide > 0). Warm-started calls converge in 1 FMA Newton step;
// cold starts use the L1-resident 256-entry dimensionless table + 2 FMA Newton steps to < 1e-13 relative accuracy.
[[nodiscard]] inline double solveDepressedQuarticTemperatureKelvin(
    double radiationFactor, double linearConductance, double rightHandSide,
    double initialTemperatureGuessKelvin = 0.0) noexcept {
    if (!(rightHandSide > 0.0) || !(radiationFactor > 0.0)) {
        return minimumRadiativeSkinTemperatureKelvin;
    }
    if (!(linearConductance > 0.0)) {
        return std::max(minimumRadiativeSkinTemperatureKelvin, std::sqrt(std::sqrt(rightHandSide / radiationFactor)));
    }

    if (initialTemperatureGuessKelvin > minimumRadiativeSkinTemperatureKelvin &&
        initialTemperatureGuessKelvin <= 1.0e5) {
        double warmTemperature = initialTemperatureGuessKelvin;
        for (int warmIteration = 0; warmIteration < 3; ++warmIteration) {
            const double guessSquared = warmTemperature * warmTemperature;
            const double guessCubed = guessSquared * warmTemperature;
            const double functionValue = std::fma(radiationFactor * guessCubed, warmTemperature,
                                                  std::fma(linearConductance, warmTemperature, -rightHandSide));
            const double derivativeValue = std::fma(4.0 * radiationFactor, guessCubed, linearConductance);
            const double step = functionValue / derivativeValue;
            const double nextTemperature = warmTemperature - step;
            if (!(nextTemperature > minimumRadiativeSkinTemperatureKelvin) || nextTemperature < 0.5 * warmTemperature ||
                nextTemperature > 2.0 * warmTemperature) {
                break;
            }
            if (std::abs(step) <= 1.0e-13 * std::max(1.0, nextTemperature)) {
                return nextTemperature;
            }
            warmTemperature = nextTemperature;
        }
    }

    const double radiativeUpperBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
    const double dimensionlessRatio = (linearConductance * radiativeUpperBound) / rightHandSide;
    const double onePlusRatio = 1.0 + dimensionlessRatio;
    const double tableCoordinate = dimensionlessRatio / onePlusRatio;
    const double scaledCoordinate = tableCoordinate * static_cast<double>(detail::depressedQuarticTableSegments);
    const std::size_t lowerIndex =
        std::min<std::size_t>(static_cast<std::size_t>(scaledCoordinate), detail::depressedQuarticTableSegments - 1U);
    const double fraction = scaledCoordinate - static_cast<double>(lowerIndex);
    const auto& seedTable = detail::acquireDepressedQuarticSeedTable();
    const double seedMultiplier =
        seedTable[lowerIndex] + fraction * (seedTable[lowerIndex + 1U] - seedTable[lowerIndex]);
    double temperatureKelvin =
        std::max(minimumRadiativeSkinTemperatureKelvin, radiativeUpperBound * (seedMultiplier / onePlusRatio));

    for (int iteration = 0; iteration < 12; ++iteration) {
        const double temperatureSquared = temperatureKelvin * temperatureKelvin;
        const double temperatureCubed = temperatureSquared * temperatureKelvin;
        const double functionValue = std::fma(radiationFactor * temperatureCubed, temperatureKelvin,
                                              std::fma(linearConductance, temperatureKelvin, -rightHandSide));
        const double derivativeValue = std::fma(4.0 * radiationFactor, temperatureCubed, linearConductance);
        if (!(derivativeValue > 0.0)) {
            break;
        }
        const double step = functionValue / derivativeValue;
        const double nextTemperature =
            std::max({minimumRadiativeSkinTemperatureKelvin, 0.5 * temperatureKelvin, temperatureKelvin - step});
        if (std::abs(nextTemperature - temperatureKelvin) <= 1.0e-13 * std::max(1.0, nextTemperature)) {
            return nextTemperature;
        }
        temperatureKelvin = nextTemperature;
    }
    return temperatureKelvin;
}

// Exact positive root of surface radiative-conductive balance:
//   emissivity * sigma * T^4 + conductance * T = signedDownwellingFlux + conductance * interiorTemperature
// Preserves negative lateral export fluxes (downwellingFlux = solar + lateral + space) before combining with crust
// conduction; strictly monotonic and convex in T > 0.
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
    return solveDepressedQuarticTemperatureKelvin(radiationFactor, conductance, rightHandSide,
                                                  initialTemperatureGuessKelvin);
}

} // namespace derivean::simulation::columnThermal
