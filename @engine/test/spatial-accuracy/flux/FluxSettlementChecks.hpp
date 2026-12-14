#pragma once
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <span>

namespace derivean::engine::test::spatialAccuracy::flux {
world::MatterView applyFluxReplacements(const world::MatterView& view,
                                        std::span<const simulation::transfer::RefinementFluxPoint> replacements);
void checkFluxSettlements();
} // namespace derivean::engine::test::spatialAccuracy::flux
