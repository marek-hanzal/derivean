#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render::world {

// Partitions visible leaves via the single-owner ThreeBandTilePartitioner and uploads Band A/B/C terrain,
// dynamic voxels, and volumetric plumes within the progressive per-frame GPU upload time budget.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     std::size_t& uploadedGeometryBytesOut,
                                                     double* uploadedGpuMillisecondsOut = nullptr);

// Records the opaque three-band terrain + dynamic voxel + sky render pass, volumetric plume pass, and HDR bloom.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
