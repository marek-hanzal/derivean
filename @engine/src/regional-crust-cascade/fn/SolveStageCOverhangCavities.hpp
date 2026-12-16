#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>

namespace derivean::engine::regionalCrustCascade {

// Solves physically anchored 3D voxel fault overhangs (inclined Anderson thrust undercuts and open extensional
// conjugate-fracture ledges) on a solved Stage C (2.0 m) outcrop tile.
// Guarantees:
// 1. Strict physical gating: steep intact bedrock (intactSlope >= 0.85 / >= 40 deg), brittle damage >= 0.25,
//    competent hanging-wall rock (>= 0.35), low granular cover (< 0.85 m), and zero active molten fluid.
// 2. Deterministic 2-ring solid-cliff anchor DAG (stencil radius <= 5, total Stage C radius <= 17 <= 22 -> zero seam)
//    enforcing >= 1.0 m solid horizontal cliff weld and >= 1.25 m solid roof slab thickness (zero floating roofs).
// 3. Zero memory allocation and immediate early-out on flat, gentle, undamaged, or molten tiles.
void solveStageCOverhangCavities(const RegionalCrustSourceView& sourceView,
                                 std::span<const core::Vector3Double> cellUnitDirections,
                                 std::span<const float> cellSpacingMetersU, std::span<const float> cellSpacingMetersV,
                                 RegionalCrustTile& tileInOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
