#pragma once

#include "thermal-history/fn/ThermalAccounting.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>

namespace derivean::simulation::planet {

// A flux contribution can round to zero even though a material stock cannot.
// A partial interval is recomputed from its left boundary, including this rounding.
[[nodiscard]] inline bool quantizeHeat(double joules, world::QuantityCount& counts) noexcept {
    if (std::abs(joules) <= 0.5 / static_cast<double>(thermalCountsPerJoule)) {
        counts = 0;
        return true;
    }
    const auto balance = world::makeBalance(0., joules, {});
    if (!balance) {
        return false;
    }
    counts = balance->internalEnergy;
    return true;
}

// Fourier's law for one contact. Both temperatures belong to the beginning
// of the same interval. Round once per face, independently of traversal order.
[[nodiscard]] inline bool conductHeat(double firstKelvin, double secondKelvin, double conductanceWattsPerKelvin,
                                      double seconds, world::QuantityCount& first,
                                      world::QuantityCount& second) noexcept {
    world::QuantityCount transfer{};
    if (!quantizeHeat((firstKelvin - secondKelvin) * conductanceWattsPerKelvin * seconds, transfer)) {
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
