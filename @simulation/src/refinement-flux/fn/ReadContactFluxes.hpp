#pragma once
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<std::vector<ContactFluxTransfer>, std::string> readContactFluxes(
    const world::MatterView& base, std::uint64_t rootIdentity, const time::PhysicalInterval& sample,
    const time::PhysicalInterval& active, std::span<const RefinementFlux> fluxes);
} // namespace derivean::simulation::transfer::detail
