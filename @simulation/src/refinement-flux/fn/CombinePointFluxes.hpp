#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"

namespace derivean::simulation::transfer::detail {
// Sign also applies to the absolute-contribution budget when stopping an active rate.
void combinePointFluxes(PointFluxChange& total, const PointFluxChange& contribution,
                        const world::ExactMaterialFieldNumber& scale);
} // namespace derivean::simulation::transfer::detail
