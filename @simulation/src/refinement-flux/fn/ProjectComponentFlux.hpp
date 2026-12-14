#pragma once
#include "refinement-flux/schema/ComponentFluxChange.hpp"
#include "refinement-flux/schema/ContactFluxProjection.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
void addComponentFlux(ComponentFluxChange& change, const RefinementFluxBasis& basis,
                      const ContactFluxProjection& projection, const world::ExactMaterialFieldNumber& rate,
                      const time::ExactSeconds& begin, const time::ExactSeconds& end);
[[nodiscard]] std::expected<void, std::string> checkComponentFlux(const ComponentFluxChange& change,
                                                                  const RefinementFluxBasis& basis, double mass,
                                                                  world::Vector3Double gradient);
} // namespace derivean::simulation::transfer::detail
