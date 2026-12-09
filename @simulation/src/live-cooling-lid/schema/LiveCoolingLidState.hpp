#pragma once

#include "parallel-brittle-bonds/schema/ParallelBondReading.hpp"

#include <cstddef>
#include <optional>

namespace derivean::simulation::liveCoolingLid {

struct LiveCoolingLidState {
    bool connected = false;
    // Once selected, the flaw is attached to the same section at every age.
    std::optional<std::size_t> cutSection;
    double initialFlawDepthMeters = 0.0;
    parallelBrittleBonds::ParallelBondReading bonds;
    double intactNeighborForceNewtons = 0.0;
    double thermalDriveWorkJoules = 0.0;
};

} // namespace derivean::simulation::liveCoolingLid
