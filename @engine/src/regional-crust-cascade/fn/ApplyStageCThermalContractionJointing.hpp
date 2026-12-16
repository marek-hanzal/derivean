#pragma once

#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>

namespace derivean::engine::regionalCrustCascade {

// Applies Goehring, Mahadevan & Morris (2009) / Budkewitsch & Robin (1994) world-fixed Voronoi polygonal thermal
// contraction jointing & broken cooling-crust slab relief onto a Stage C (2.0 m/cell) tile.
// Driven strictly by EOS cooling contraction strain (alpha_L * max(0, T_solidus - T_skin)) vs tensile failure strain:
// exact 0.000000 m on molten sheets (T >= T_solidus) and trivially flat spheres, < 1 mm seams across tile boundaries,
// and exact intact + granular + mobileFluid elevation accounting.
void applyStageCThermalContractionJointing(std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV, RegionalCrustTile& tileInOut,
                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
