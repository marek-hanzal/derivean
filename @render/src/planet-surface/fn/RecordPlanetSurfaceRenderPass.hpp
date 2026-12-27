#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render::world {

// Uploads volumetric terrain bricks, dirty static/dynamic surface geometry, dynamic voxels, and volumetric plumes.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut,
                                                     std::size_t& uploadedGeometryBytesOut);

// Records the opaque surface + dynamic voxel + sky render pass, volumetric plume pass, and HDR bloom resolve.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
