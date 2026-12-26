#pragma once

#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

namespace derivean::render::world {

// Layer 1: Asymmetric horizontal sedimentary bedding ledges, cross-bedded laminae, orthogonal joints, and shale
// partings.
[[nodiscard]] SurfaceDetailHeightField generateStratifiedSandstoneDetailField();

// Layer 3: Vertical solution-fluted rillenkarren grooves, wavy horizontal stylolites, block fractures, and pale wear.
[[nodiscard]] SurfaceDetailHeightField generateKarstLimestoneDetailField();

} // namespace derivean::render::world
