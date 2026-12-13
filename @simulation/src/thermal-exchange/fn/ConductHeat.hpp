#pragma once

#include "thermal-history/fn/ThermalAccounting.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>

namespace derivean::simulation::planet {

// Fourier's law for one contact. Both temperatures belong to the beginning
// of the same interval. Round once per face, independently of traversal order.
[[nodiscard]] inline bool conductHeat(double firstKelvin, double secondKelvin, double conductanceWattsPerKelvin,
                                      double seconds, world::QuantityCount& first,
                                      world::QuantityCount& second) noexcept {
    world::QuantityCount transfer{};
    if (!world::quantizeHeat((firstKelvin - secondKelvin) * conductanceWattsPerKelvin * seconds, transfer)) {
        return false;
    }
    world::QuantityCount remaining{};
    world::QuantityCount received{};
    if (__builtin_sub_overflow(first, transfer, &remaining) || __builtin_add_overflow(second, transfer, &received)) {
        return false;
    }
    first = remaining;
    second = received;
    return true;
}

} // namespace derivean::simulation::planet
