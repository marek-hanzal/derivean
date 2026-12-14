#pragma once
#include "calculation-graph/schema/CalculationContext.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <functional>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
using RefinementRequestLaw = std::function<std::expected<std::vector<RefinementCandidate>, std::string>(
    const world::MatterView&, const graph::CalculationContext&)>;
using RefinementFluxLaw = std::function<std::expected<RefinementFluxBatch, std::string>(
    const world::MatterView&, const graph::CalculationContext&)>;

struct RefinementInputs {
    RefinementRequestLaw requests{};
    RefinementFluxLaw flux{};
};
} // namespace derivean::simulation::refinement
