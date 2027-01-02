#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

// Matches Slang UnifiedFluidNarrowRangeUniforms (80 bytes = 5 x 16B std140).
// Drives Layer C particle sphere splatting, Truong & Yuksel (2018) 2-pass Narrow-Range Bilateral Depth Filter,
// and seamless composite into activeSceneColorTarget.
struct alignas(16) UnifiedFluidNarrowRangeUniforms {
    // xy: viewport origin [px], zw: inverse backing texture dimensions (1 / width, 1 / height).
    glm::vec4 viewportOriginAndInverseTargetSize{0.0f, 0.0f, 0.0f, 0.0f};
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrOutput (> 0.5), w: hasOpaqueSceneCopy (> 0.5).
    glm::vec4 projectionNearFarAndFlags{0.1f, 100000.0f, 0.0f, 0.0f};
    // x: filterRadiusPixels, y: spatialSigmaPixels, z: narrowRangeThresholdMeters, w: particleVisualRadiusMeters.
    glm::vec4 filterKernelParameters{6.0f, 3.2f, 0.72f, 0.28f};
    // xy: filter pass direction ((1, 0) horizontal, (0, 1) vertical), zw: tanHalfFovX, tanHalfFovY.
    glm::vec4 filterDirectionAndTangentHalfFieldOfView{1.0f, 0.0f, 1.0f, 0.57735f};
    // x: targetWidthPixels, y: targetHeightPixels, z: viewportWidthPixels, w: viewportHeightPixels.
    glm::uvec4 targetAndViewportDimensions{0U, 0U, 0U, 0U};
};

static_assert(sizeof(UnifiedFluidNarrowRangeUniforms) == 80U && alignof(UnifiedFluidNarrowRangeUniforms) == 16U);

} // namespace derivean::render::unifiedFluid
