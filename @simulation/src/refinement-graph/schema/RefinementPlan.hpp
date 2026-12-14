#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementPlan {
    world::MatterView source;
    std::vector<RefinementCandidate> candidates;
    RefinementSelection selection;
    std::vector<std::shared_ptr<const std::vector<std::uint32_t>>> owners;
    std::vector<std::optional<interval::IntervalPosition>> futureStarts;
    std::uint64_t candidateTests;
    std::vector<interval::PositionIdentity> knownCutBoundaries{};
};
} // namespace derivean::simulation::refinement
