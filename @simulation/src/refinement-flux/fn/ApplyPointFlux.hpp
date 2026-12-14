#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<world::MaterialPointInput, std::string> applyPointFlux(
    const world::MaterialPointInput& before, const RefinementFluxBasis& basis, const PointFluxChange& change,
    std::optional<FluxEnclosure>& previousEnergy);
} // namespace derivean::simulation::transfer::detail
