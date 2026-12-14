#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/FluxKineticState.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<FluxKineticState, std::string> measurePointFlux(const world::MaterialPointInput& initial,
                                                                            const RefinementFluxBasis& basis,
                                                                            const PointFluxChange& integrated);
[[nodiscard]] std::expected<void, std::string> checkFluxVacuumEnergy(const world::MaterialPointInput& initial,
                                                                     const RefinementFluxBasis& basis,
                                                                     const AffineFluxChange& integrated,
                                                                     const FluxKineticState& state);
} // namespace derivean::simulation::transfer::detail
