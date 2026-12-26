#pragma once

#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::world {

// Normalizes relief height and neutral albedo modulation, computes periodic Scharr tangent-space normals,
// 8-direction horizon-scan cavity ambient occlusion (Max 1988; Bavoil et al. 2008), convex curvature edge wear,
// and a complete Toksvig (2005) mipmap pyramid with propagated unresolved normal slope variance (docs/credits.md).
void bakeSurfaceDetailLayerMips(const SurfaceDetailHeightField& field, std::uint32_t widthTexels,
                                std::uint32_t heightTexels, std::uint32_t mipLevelCount,
                                std::span<std::vector<std::uint8_t>> normalHeightCavitySlicesOut,
                                std::span<std::vector<std::uint8_t>> materialDetailSlicesOut);

} // namespace derivean::render::world
