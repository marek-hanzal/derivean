#pragma once
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <map>

namespace derivean::simulation::transfer::detail {
struct PointFluxTimeline {
    RefinementFluxBasis basis;
    std::map<time::ExactSeconds, PointFluxChange> rateBoundaries;
};
} // namespace derivean::simulation::transfer::detail
