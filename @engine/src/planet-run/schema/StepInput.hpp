#pragma once

#include <concepts>
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::engine::planetRun {

// Preserves the caller's sign cleanly without multiprecision integers.
struct StepInput {
    template <std::signed_integral Integer>
    constexpr StepInput(Integer input) noexcept
        : negative(input < 0), value(input < 0 ? 0U : static_cast<std::uint64_t>(input)) {
    }

    template <std::unsigned_integral Integer>
        requires(!std::same_as<Integer, bool>)
    constexpr StepInput(Integer input) noexcept : negative(false), value(static_cast<std::uint64_t>(input)) {
    }

    bool negative = false;
    std::uint64_t value = 0U;
};

} // namespace derivean::engine::planetRun
