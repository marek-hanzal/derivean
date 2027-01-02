#pragma once

#include "planet-surface/schema/PlanetSurfaceFrameTargetPlan.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadInputs.hpp"

#include <cstddef>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace filmicPostProcess {
class FilmicPostProcess;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace temporalSuperResolution {
class TemporalSuperResolutionPass;
}

namespace world {

struct PlanetSurfaceDrawOptions;
struct PlanetSurfacePreparedFrame;

// Resolves the backing depth extent, linear HDR target, and active internal TSR/DRS scene viewport prior to GPU
// terrain/fluid culling so previous-frame Hi-Z validation uses the exact active DRS internal viewport.
[[nodiscard]] bool preparePlanetSurfaceFrameTargetPlan(
    const device::GraphicsDevice* graphicsDevice, filmicPostProcess::FilmicPostProcess* filmicPostProcess,
    temporalSuperResolution::TemporalSuperResolutionPass* temporalSuperResolutionPass,
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer,
    const PlanetSurfacePreparedFrame& preparedFrame, const PlanetSurfaceDrawOptions& options,
    PlanetSurfaceFrameTargetPlan& frameTargetPlanOut) noexcept;

// Updates ColumnContextClipmap, Sparse 3D SDF brick pool, GPU terrain/fluid meshlets, 3D surfels, dynamic voxels,
// and volumetric plumes within the progressive per-frame GPU upload budget.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs,
                                                     std::size_t& uploadedGeometryBytesOut,
                                                     double* uploadedGpuMillisecondsOut = nullptr);

// Records unified Visibility Buffer + Reversed-Z Hi-Z passes, Virtual Shadow Maps, contact shadows, single fullscreen
// deferred shading, translucent GPU fluid, volumetric plumes, TSR resolve + RCAS, and filmic post-processing.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace world
} // namespace derivean::render
