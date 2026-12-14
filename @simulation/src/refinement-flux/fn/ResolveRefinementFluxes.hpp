#pragma once
#include "interval/schema/Interval.hpp"
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::transfer {
// Submit at most one oriented flux for a contact and any overlapping time interior.
// Empty time intersections and pairs without a positive-area contact produce no change.
// An empty settlement interval uses the whole sample root. Energy exchange is prescribed for the settlement interval.
// Returns validated replacements in point order, bound to the exact input view by the caller's attempt.
[[nodiscard]] std::expected<std::vector<RefinementFluxPoint>, std::string> resolveRefinementFluxes(
    const world::MatterView& base, const interval::Interval& root, const time::PhysicalInterval& sample,
    std::span<const RefinementFlux> fluxes, std::span<const RefinementEnergyExchange> energyExchanges = {},
    const interval::Interval& settlementInterval = {});
} // namespace derivean::simulation::transfer
