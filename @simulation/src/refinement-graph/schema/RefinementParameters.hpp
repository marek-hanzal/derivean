#pragma once
#include "interval/schema/Interval.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <cstddef>
#include <memory>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementParameters {
    std::shared_ptr<const RefinementInputs> laws;
    interval::Interval root;
    time::PhysicalInterval physical;
    RefinementCost remaining;
    std::size_t maximumRequests;
    std::size_t maximumFluxes;
    std::size_t pendingIntervals = 0;
    std::vector<interval::PositionIdentity> pendingCutBoundaries{};
};
} // namespace derivean::simulation::refinement
