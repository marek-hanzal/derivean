#pragma once
#include "interval/schema/LocalCoordinate.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include <cstddef>
#include <optional>

namespace derivean::simulation::refinement {
struct LocatedRefinement {
    std::size_t original;
    interval::PositionIdentity start;
    interval::LocalCoordinate end;
    std::optional<interval::LocalCoordinate> cut;
};
} // namespace derivean::simulation::refinement
