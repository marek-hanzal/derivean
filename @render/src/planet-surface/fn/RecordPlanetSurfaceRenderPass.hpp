#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render::world {

// Uploads volumetric terrain bricks, dirty static/dynamic surface geometry, dynamic voxels, and volumetric plumes
// within the progressive per-frame GPU upload time budget when progressive streaming is enabled.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut,
                                                     std::size_t& uploadedGeometryBytesOut,
                                                     double* uploadedGpuMillisecondsOut = nullptr);

// Records the opaque surface + dynamic voxel + sky render pass, volumetric plume pass, and HDR bloom resolve.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
