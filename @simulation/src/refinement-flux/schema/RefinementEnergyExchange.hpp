#pragma once
#include <cstdint>

namespace derivean::simulation::transfer {
struct RefinementEnergyExchange {
    std::uint32_t point;
    // Explicit law-owned local conversion. Positive means internal energy becomes resolved motion.
    double internalToKineticJoules;
};
} // namespace derivean::simulation::transfer
