#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<void, std::string> checkKineticFlux(const world::MaterialPointInput& before,
                                                                const world::MaterialPointInput& after,
                                                                const RefinementFluxBasis& basis,
                                                                const AffineFluxChange& kineticEnergy,
                                                                std::optional<FluxEnclosure>& previousEnergy);
} // namespace derivean::simulation::transfer::detail
