#pragma once

namespace derivean::simulation::planet {

struct MagmaCooling {
    double travelSeconds{};
    double finalJoulesPerKilogram{};
    double meltMassFraction{};
    double temperatureKelvin{};
};

} // namespace derivean::simulation::planet
