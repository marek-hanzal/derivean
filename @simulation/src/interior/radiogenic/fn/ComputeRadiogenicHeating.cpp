#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

namespace {

struct RadiogenicIsotope {
    double presentPowerWattsPerKilogram;
    double halfLifeSeconds;
};

std::array<RadiogenicIsotope, 4> getRadiogenicIsotopes(const PlanetInteriorConfiguration& configuration) noexcept {
    return {{
        {configuration.uranium238PresentPowerWattsPerKilogram, configuration.uranium238HalfLifeSeconds},
        {configuration.uranium235PresentPowerWattsPerKilogram, configuration.uranium235HalfLifeSeconds},
        {configuration.thorium232PresentPowerWattsPerKilogram, configuration.thorium232HalfLifeSeconds},
        {configuration.potassium40PresentPowerWattsPerKilogram, configuration.potassium40HalfLifeSeconds},
    }};
}

} // namespace

double computeInstantaneousRadiogenicPowerWattsPerKilogram(const PlanetInteriorConfiguration& configuration,
                                                           double planetaryAgeSeconds) noexcept {
    if (!configuration.enableRadiogenicDecay) {
        return 0.0;
    }
    const double clampedAgeSeconds = std::max(0.0, planetaryAgeSeconds);
    const double timeBeforePresentSeconds = configuration.radiogenicReferenceAgeSeconds - clampedAgeSeconds;
    double totalPowerWattsPerKilogram = 0.0;

    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        totalPowerWattsPerKilogram +=
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentSeconds);
    }
    return totalPowerWattsPerKilogram;
}

double computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(const PlanetInteriorConfiguration& configuration,
                                                                double startPlanetaryAgeSeconds,
                                                                double deltaSeconds) noexcept {
    if (!configuration.enableRadiogenicDecay || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const double clampedStartAgeSeconds = std::max(0.0, startPlanetaryAgeSeconds);
    const double timeBeforePresentAtStart = configuration.radiogenicReferenceAgeSeconds - clampedStartAgeSeconds;
    double totalSpecificEnergyJoulesPerKilogram = 0.0;

    // Exact closed-form analytical integral over [t0, t0 + dt] (Turcotte & Schubert 2014).
    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        const double powerAtStart =
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentAtStart);
        const double decayArgument = decayConstant * deltaSeconds;
        const double integratedDuration =
            (decayArgument < 1.0e-7)
                ? (deltaSeconds * (1.0 - 0.5 * decayArgument + (1.0 / 6.0) * decayArgument * decayArgument))
                : (-std::expm1(-decayArgument) / decayConstant);
        totalSpecificEnergyJoulesPerKilogram += powerAtStart * integratedDuration;
    }
    return totalSpecificEnergyJoulesPerKilogram;
}

double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(const PlanetInteriorConfiguration& configuration,
                                                             double startPlanetaryAgeSeconds,
                                                             double deltaSeconds) noexcept {
    if (configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    return computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(configuration, startPlanetaryAgeSeconds,
                                                                    deltaSeconds) /
           configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
}

} // namespace derivean::simulation::interior
