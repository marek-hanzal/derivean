#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include <optional>

namespace derivean::simulation::refinement {
enum class RefinementAxis { space, time };

struct RefinementChange {
    RefinementAxis axis;
    std::optional<interval::IntervalPosition> cut;
};
} // namespace derivean::simulation::refinement
