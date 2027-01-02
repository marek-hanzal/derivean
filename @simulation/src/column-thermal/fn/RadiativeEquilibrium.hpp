#pragma once

#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/fn/DepressedQuarticSolver.hpp"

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
        thermodynamics::evaluateChebyshevExponential(-std::min(std::max(atmosphericInfraredOpticalDepth, 0.0), 80.0));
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

// Exact positive root of the depressed quartic radiationFactor * T^4 + linearConductance * T = rightHandSide
// (radiationFactor > 0, linearConductance >= 0, rightHandSide > 0). Cold starts evaluate the 288-byte consteval
// piecewise Chebyshev seed + 1 exact FMA Newton correction to < 5e-15 (53-bit exact under safeguard).
[[nodiscard]] inline double solveDepressedQuarticTemperatureKelvin(
    double radiationFactor, double linearConductance, double rightHandSide,
    double initialTemperatureGuessKelvin = 0.0) noexcept {
    return thermodynamics::solveDepressedQuarticPositiveRoot(radiationFactor, linearConductance, rightHandSide,
                                                             minimumRadiativeSkinTemperatureKelvin,
                                                             initialTemperatureGuessKelvin);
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
