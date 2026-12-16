#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>

namespace derivean::engine::regionalCrustCascade {

// Strictly conservative finite-volume Stage B (16 m) brittle fault-scarp localization pass (stencil radius 2).
// Sharpens Nyquist-band-limited Stage A fault ramps (256 m) into crisp 45-70 deg intact bedrock scarps, faceted
// buttresses, and conjugate fracture couloirs modulated by world-fixed rock-strength heterogeneity while preserving
// exact volume conservation, < 0.5 mm Stage B seams, and exact zero change on flat, undamaged, or molten surfaces.
void applyStageBBrittleScarpSharpening(const RegionalCrustSourceView& sourceView,
                                       std::span<const core::Vector3Double> cellUnitDirections,
                                       std::span<const float> cellSpacingMetersU,
                                       std::span<const float> cellSpacingMetersV,
                                       std::span<const float> cellAreaSquareMeters,
                                       std::span<const float> rockCohesionPascals, RegionalCrustTile& tileInOut,
                                       core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
