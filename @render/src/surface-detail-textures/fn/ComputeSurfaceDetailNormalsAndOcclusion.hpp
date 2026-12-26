#pragma once

#include "surface-detail-textures/schema/BakedSurfaceDetailTexel.hpp"
#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::world {

// Normalizes height and neutral albedo modulation, then derives periodic Scharr tangent-space normals,
// multi-scale convex ridge edge wear, and periodic 8-direction horizon-scan cavity ambient occlusion
// (Max 1988; Bavoil et al. 2008; Jimenez et al. 2016 — see docs/credits.md).
[[nodiscard]] std::vector<BakedSurfaceDetailTexel> computeSurfaceDetailBaseTexels(const SurfaceDetailHeightField& field,
                                                                                  std::uint32_t widthTexels,
                                                                                  std::uint32_t heightTexels);

} // namespace derivean::render::world
