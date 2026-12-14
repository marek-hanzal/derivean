#pragma once
#include "interval/schema/Interval.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <cstddef>
#include <memory>

namespace derivean::simulation::refinement {
struct RefinementParameters {
    std::shared_ptr<const RefinementInputs> laws;
    interval::Interval root;
    time::PhysicalInterval physical;
    RefinementCost remaining;
    std::size_t maximumRequests;
    std::size_t maximumFluxes;
    std::size_t pendingIntervals = 0;
};
} // namespace derivean::simulation::refinement
