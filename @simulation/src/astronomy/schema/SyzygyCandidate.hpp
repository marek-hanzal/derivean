#pragma once

#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Result of a geocentric Sun-Moon syzygy (conjunction or opposition) bracket and refinement search.
struct SyzygyCandidate {
    bool found = false;
    double elapsedFromStartSeconds = 0.0;
    time::SimulationClock clock{};
    double alignmentDotProduct = 0.0;
};

} // namespace derivean::simulation::astronomy
