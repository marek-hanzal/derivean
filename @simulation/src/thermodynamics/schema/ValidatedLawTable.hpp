#pragma once

#include "thermodynamics/schema/ComponentLaw.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::thermodynamics {

// Pre-validated component-law lookup table hoisted out of per-cell composition binding.
struct ValidatedLawTable {
    static constexpr std::size_t directLookupCapacity = 32U;

    std::array<const ComponentLaw*, directLookupCapacity> directLookup{};
    std::span<const ComponentLaw> fallbackLaws;
};

} // namespace derivean::simulation::thermodynamics
