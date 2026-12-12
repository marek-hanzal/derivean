#pragma once

#include "chemistry/constant/OxideBasis.hpp"

namespace derivean::simulation::chemistry {

// One independent coordinate per element. A listed element counts formula units,
// all others count atoms. Keep the original oxygen to avoid subtractive loss on inversion.
struct OxideAmounts {
    std::array<double, elementCount> moles{};
};

} // namespace derivean::simulation::chemistry
