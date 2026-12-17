#pragma once

#include "sample-time/schema/ExactSeconds.hpp"

#include <cstdint>

namespace derivean::simulation::history {

struct HistoryPosition {
    std::uint64_t runIdentifier = 0U;
    std::uint64_t publishSequence = 0U;
    time::ExactSeconds exactTimeSeconds{};
    std::uint32_t clockModeIdentifier = 0U;
    std::uint64_t rootIntervalIndex = 0U;
    std::uint32_t phaseIdentifier = 0U;
    std::uint32_t substepIndex = 0U;

    bool operator==(const HistoryPosition&) const = default;
};

} // namespace derivean::simulation::history
