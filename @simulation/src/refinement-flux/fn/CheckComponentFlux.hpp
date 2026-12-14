#pragma once
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<void, std::string> checkComponentFlux(const AffineFluxChange& contribution,
                                                                  const RefinementFluxBasis& basis, double mass,
                                                                  world::Vector3Double gradient);
} // namespace derivean::simulation::transfer::detail
