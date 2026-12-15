#pragma once

#include "matter/schema/CompensatedSum.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/fn/SphericalGeometry.hpp"

#include <cmath>
#include <span>

namespace derivean::world {

// Neumaier (1974) compensated summation.
inline void accumulate(CompensatedSum& total, double amount) noexcept {
    const double next = total.sum + amount;
    total.remainder +=
        std::abs(total.sum) >= std::abs(amount) ? (total.sum - next) + amount : (amount - next) + total.sum;
    total.sum = next;
}

[[nodiscard]] inline double combined(const CompensatedSum& total) noexcept {
    return total.sum + total.remainder;
}

[[nodiscard]] inline double componentMassKilograms(std::span<const ComponentMass> components) noexcept {
    CompensatedSum total{};
    for (const auto& entry : components) {
        accumulate(total, entry.kilograms);
    }
    return combined(total);
}

} // namespace derivean::world
