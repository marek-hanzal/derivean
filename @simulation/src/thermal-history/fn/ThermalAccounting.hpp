#pragma once

#include "thermal-history/schema/ThermalAmount.hpp"
#include "world-balance/fn/Quantities.hpp"
#include <cstdint>

namespace derivean::simulation::planet {

inline constexpr world::QuantityCount thermalCountsPerJoule =
    std::uint64_t{1} << static_cast<unsigned>(world::internalEnergyFractionBits);

[[nodiscard]] inline bool validCumulativeHeat(ThermalAmount amount) noexcept {
    return amount.wholeJoules >= 0 && amount.fractionalCounts >= 0 && amount.fractionalCounts < thermalCountsPerJoule;
}

// Both inputs have canonical tails. Combine the carry with an operand
// before adding whole joules so cancellation at the signed limits is safe.
[[nodiscard]] inline bool addThermalAmount(ThermalAmount& total, ThermalAmount operand) noexcept {
    const auto fraction = total.fractionalCounts + operand.fractionalCounts;
    const bool carry = fraction >= thermalCountsPerJoule;
    auto first = total.wholeJoules;
    if (carry) {
        if (operand.wholeJoules < 0) {
            ++operand.wholeJoules;
        } else if (__builtin_add_overflow(first, 1, &first)) {
            return false;
        }
    }
    world::QuantityCount whole{};
    if (__builtin_add_overflow(first, operand.wholeJoules, &whole)) {
        return false;
    }
    total = {whole, carry ? fraction - thermalCountsPerJoule : fraction};
    return true;
}

[[nodiscard]] inline bool subtractThermalAmount(ThermalAmount& total, ThermalAmount operand) noexcept {
    const auto fraction = total.fractionalCounts - operand.fractionalCounts;
    auto first = total.wholeJoules;
    if (fraction < 0) {
        if (operand.wholeJoules < 0) {
            ++operand.wholeJoules;
        } else if (__builtin_sub_overflow(first, 1, &first)) {
            return false;
        }
    }
    world::QuantityCount whole{};
    if (__builtin_sub_overflow(first, operand.wholeJoules, &whole)) {
        return false;
    }
    total = {whole, fraction < 0 ? fraction + thermalCountsPerJoule : fraction};
    return true;
}

[[nodiscard]] inline bool addThermalCounts(ThermalAmount& total, world::QuantityCount counts) noexcept {
    // Subtracting the unsigned low bits rounds towards minus infinity,
    // including the smallest signed count which is already an exact multiple.
    const auto tail = static_cast<world::QuantityCount>(static_cast<world::UnsignedCount>(counts) &
                                                        static_cast<world::UnsignedCount>(thermalCountsPerJoule - 1));
    return addThermalAmount(total, {(counts - tail) / thermalCountsPerJoule, tail});
}

[[nodiscard]] inline double thermalJoules(ThermalAmount amount) noexcept {
    return world::wholeUnits(amount.wholeJoules) +
           static_cast<double>(static_cast<std::uint32_t>(amount.fractionalCounts)) /
               static_cast<double>(thermalCountsPerJoule);
}

} // namespace derivean::simulation::planet
