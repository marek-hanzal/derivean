#pragma once

namespace derivean::simulation::initialPlanet {
// Scenario inputs and their provenance are documented in docs/initial-planet.md.
struct Parameters {
    double massKilograms = 0.85 * 5.97217e24;
    double ironMassFraction = 0.30;
    double silicateMassFraction = 0.70;
    double potentialTemperatureKelvin = 2400.0;

    bool operator==(const Parameters&) const = default;
};
} // namespace derivean::simulation::initialPlanet
