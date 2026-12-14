#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<void, std::string> checkKineticFlux(const world::MaterialPointInput& before,
                                                                const world::MaterialPointInput& after,
                                                                const RefinementFluxBasis& basis,
                                                                const AffineFluxChange& kineticEnergy);
} // namespace derivean::simulation::transfer::detail
