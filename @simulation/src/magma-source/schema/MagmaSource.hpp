#pragma once

#include "world-magma/schema/MagmaAmount.hpp"

namespace derivean::simulation::planet {

struct MagmaSource {
    // Potential withdrawal within the retained stock. The thermal state
    // describes the original mixture before rounding to whole mass counts.
    world::MagmaAmount liquid{};
    double temperatureKelvin{};
    double meltMassFraction{};
    double solidusKelvin{};
};

} // namespace derivean::simulation::planet
