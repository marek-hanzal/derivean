#pragma once
#include "interval/schema/LocalCoordinate.hpp"

namespace derivean::simulation::interval {
struct PositionIdentity {
    std::uint64_t rootIdentity;
    LocalCoordinate coordinate;

    bool operator==(const PositionIdentity&) const = default;
};

[[nodiscard]] std::partial_ordering operator<=>(PositionIdentity left, PositionIdentity right);
} // namespace derivean::simulation::interval
