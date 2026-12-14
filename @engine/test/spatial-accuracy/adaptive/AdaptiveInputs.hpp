#pragma once

#include "calculation-graph/schema/CalculationContext.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-request/schema/RefinementRegion.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <optional>

namespace derivean::engine::test::spatialAccuracy::adaptive {
[[nodiscard]] simulation::refinement::RefinementRegion laneRegion(double startMeters, double readReachMeters);

[[nodiscard]] std::optional<simulation::refinement::RefinementCandidate> laneSpaceRequest(
    const world::MatterView& matter, const simulation::graph::CalculationContext& context, double startMeters,
    std::optional<simulation::refinement::ActivitySource> signal, bool known = true);
[[nodiscard]] simulation::refinement::RefinementCandidate laneTimeRequest(
    const simulation::graph::CalculationContext& context);

[[nodiscard]] simulation::refinement::RefinementFluxBatch acrossLaneContact(
    const world::MatterView& matter, const simulation::graph::CalculationContext& context);
} // namespace derivean::engine::test::spatialAccuracy::adaptive
