#pragma once

#include "tectonic-plates/schema/SymmetricTensor3x3.hpp"

#include <cstddef>

namespace derivean::simulation::tectonicPlates {

// Symmetric viscous resistance tensor coupling relative rigid-body rotation between two adjacent tectonic plates.
struct PlatePairMarginCoupling {
    std::size_t firstPlateSlot = 0U;
    std::size_t secondPlateSlot = 0U;
    SymmetricTensor3x3 resistanceTensor{};
};

} // namespace derivean::simulation::tectonicPlates
