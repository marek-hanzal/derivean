#pragma once
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementPlan {
    world::MatterView source;
    std::vector<RefinementCandidate> candidates;
    RefinementSelection selection;
    std::vector<std::shared_ptr<const std::vector<std::uint32_t>>> owners;
    std::uint64_t candidateTests;
};
} // namespace derivean::simulation::refinement
