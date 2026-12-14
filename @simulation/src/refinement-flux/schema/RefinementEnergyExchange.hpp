#pragma once
#include <cstdint>

namespace derivean::simulation::transfer {
struct RefinementEnergyExchange {
    std::uint32_t point;
    // Local conversion integrated over the settlement interval. Positive means internal energy becomes resolved motion.
    double internalToKineticJoules;
};
} // namespace derivean::simulation::transfer
