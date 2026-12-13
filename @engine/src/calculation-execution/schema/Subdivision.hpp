#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include <cstdint>

namespace derivean::engine::execution::detail {
struct Subdivision {
    simulation::interval::IntervalPosition position;
    std::uint32_t requester;
};
} // namespace derivean::engine::execution::detail
