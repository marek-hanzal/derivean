#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render::world {

// Plans and uploads unified CDLOD terrain tiles, companion fluid, dynamic voxels, and volumetric plumes within the
// progressive per-frame GPU upload budget.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     std::size_t& uploadedGeometryBytesOut,
                                                     double* uploadedGpuMillisecondsOut = nullptr);

// Records 3-cascade shadows, reversed-Z depth prepass, compute GTAO, Early-Z reused opaque pass, translucent fluid
// pass, volumetric plumes, and HDR bloom.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
