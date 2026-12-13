#pragma once
#include "matter/schema/CompensatedSum.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <span>

namespace derivean::world {
inline void accumulate(CompensatedSum& accumulator, double amount) {
    const auto [sum, roundoff] = exactSum(accumulator.sum, amount);
    accumulator.sum = sum;
    accumulator.remainder += roundoff;
}

[[nodiscard]] inline double combined(CompensatedSum accumulator) {
    return accumulator.sum + accumulator.remainder;
}

// Validation, point reads and volume totals use the same component-key order and rounding.
[[nodiscard]] inline double componentMassKilograms(std::span<const ComponentMass> components) {
    CompensatedSum total;
    for (const auto& component : components) {
        accumulate(total, component.kilograms);
    }
    return combined(total);
}
} // namespace derivean::world
