#pragma once

#include <cstddef>

namespace derivean::simulation::floatingCrackGrowth {

struct FloatingCrackSpecimen {
    std::size_t cell = 0;
    double startingDepthFraction = 0.0;
    double toughnessPascalRootMeters = 0.0;
};

} // namespace derivean::simulation::floatingCrackGrowth
