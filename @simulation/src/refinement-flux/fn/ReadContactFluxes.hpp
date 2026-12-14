#pragma once
#include "interval/schema/Interval.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<std::vector<ContactFluxTransfer>, std::string> readContactFluxes(
    const world::MatterView& base, const interval::Interval& root, const time::PhysicalInterval& sample,
    std::span<const RefinementFlux> fluxes);
} // namespace derivean::simulation::transfer::detail
