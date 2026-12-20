#pragma once

#include <cstddef>
#include <vector>

namespace derivean::simulation::columnImpacts {

// Causal arrival timestamps of sub-resolution macro craters appended during applyIncomingColumnBolides so post-step
// advection and viscoelastic relaxation advance each newly formed crater only over its exact remaining lifetime.
struct NewlyCreatedMacroCraters {
    std::size_t firstNewMacroCraterIndex = 0U;
    std::vector<double> arrivalTimesSeconds;
};

} // namespace derivean::simulation::columnImpacts
