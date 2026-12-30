#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render::world {

// Updates ColumnContextClipmap, Sparse 3D SDF brick pool, GPU terrain/fluid meshlets, 3D surfels, dynamic voxels,
// and volumetric plumes within the progressive per-frame GPU upload budget.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     std::size_t& uploadedGeometryBytesOut,
                                                     double* uploadedGpuMillisecondsOut = nullptr);

// Records 4-cascade shadows, unified Visibility Buffer + 2-pass Reversed-Z Hi-Z passes, visibility-depth GTAO,
// single fullscreen deferred shading, translucent GPU fluid, volumetric plumes, and pre-AgX HDR bloom.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
