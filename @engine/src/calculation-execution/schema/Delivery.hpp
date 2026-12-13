#pragma once
#include "calculation-execution/schema/Occurrence.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include <string_view>

namespace derivean::engine::execution::detail {
struct Delivery {
    std::uint32_t source;
    std::uint64_t sourceArea;
    std::uint32_t field;
    std::string_view recipient;
    std::uint64_t area;
    simulation::interval::IntervalPosition position;
    simulation::interval::PositionIdentity identity;
    bool feedback = false;

    bool operator==(const Delivery& other) const {
        return source == other.source && sourceArea == other.sourceArea && field == other.field &&
               recipient == other.recipient && area == other.area && identity == other.identity;
    }
};
} // namespace derivean::engine::execution::detail
