#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/ContactFluxProjection.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] RefinementFluxBasis refinementFluxBasis(const world::MaterialVolume& extent);
[[nodiscard]] ContactFluxProjection projectContactPosition(const RefinementFluxBasis& basis,
                                                           const world::ExactPosition& position);
void addAffineFlux(AffineFluxChange& change, const world::ExactMaterialFieldNumber& amount,
                   const ContactFluxProjection& projection);
[[nodiscard]] std::expected<void, std::string> applyAffineFlux(const RefinementFluxBasis& basis,
                                                               const AffineFluxChange& change, double& amount,
                                                               world::Vector3Double& gradient);
} // namespace derivean::simulation::transfer::detail
