#pragma once

namespace derivean::simulation::planet {

// Derived from the current portions at the pressure of the sample.
// An aggregate reports mass-weighted readings, without equilibrating the owners.
struct SilicateThermalState {
    double temperatureKelvin{};
    double meltMassFraction{};
    double solidusKelvin{};
    double liquidusKelvin{};
};

} // namespace derivean::simulation::planet
