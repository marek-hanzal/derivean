#pragma once
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include <cstddef>
#include <cstdint>

namespace derivean::engine::refinement {
struct RefinementLimits {
    simulation::refinement::RefinementCost budget{4096, 64 * 1024 * 1024};
    world::MatterRefinementLimits matter{};
    std::size_t maximumSpatialRepairs = 32;
    std::uint64_t maximumEvaluations = 4096;
    std::size_t maximumRequestsPerInterval = 4096;
    std::size_t maximumFluxesPerInterval = 4096;
};
} // namespace derivean::engine::refinement
