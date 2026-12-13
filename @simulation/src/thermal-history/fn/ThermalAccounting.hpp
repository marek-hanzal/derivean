#pragma once

#include "thermal-history/schema/ThermalAmount.hpp"
#include "world-balance/constant/Resolution.hpp"

namespace derivean::simulation::planet {

inline constexpr world::QuantityCount thermalCountsPerJoule = world::QuantityCount{1}
                                                              << world::internalEnergyFractionBits;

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
    const auto whole = counts >> world::internalEnergyFractionBits;
    return addThermalAmount(total, {whole, counts & (thermalCountsPerJoule - 1)});
}

[[nodiscard]] inline double thermalJoules(ThermalAmount amount) noexcept {
    return static_cast<double>(amount.wholeJoules) +
           static_cast<double>(amount.fractionalCounts) / static_cast<double>(thermalCountsPerJoule);
}

} // namespace derivean::simulation::planet
