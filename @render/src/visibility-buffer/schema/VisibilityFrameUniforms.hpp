#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::visibilityBuffer {

// Shared 112-byte std140 camera ray basis, viewport geometry, and sub-pixel jitter uniform block consumed by
// SyncVisibilityDepth, all per-channel Compute Visibility Resolve shaders, Band A SDF raymarching, 3D surfels, and
// DeferredFullscreen.vert.slang.
struct alignas(16) VisibilityCameraFrameUniforms {
    // xyz: unit camera look vector in eye-relative chart coordinates, w: nearPlaneMeters.
    glm::vec4 viewLookAndNearPlaneMeters{0.0f, 0.0f, -1.0f, 0.06f};
    // xyz: camera right vector scaled by tan(0.5 * verticalFieldOfView) * aspectRatio, w: farPlaneMeters.
    glm::vec4 viewRightScaledAndFarPlaneMeters{1.0f, 0.0f, 0.0f, 2097152.0f};
    // xyz: camera orthonormal up vector scaled by tan(0.5 * verticalFieldOfView), w: reserved.
    glm::vec4 viewUpScaledAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    // xy: viewport origin in target pixels, zw: inverse viewport width and height.
    glm::vec4 viewportOriginAndInverseSize{0.0f, 0.0f, 1.0f, 1.0f};
    // x: targetWidthPixels, y: targetHeightPixels, z: viewportOriginX, w: viewportOriginY.
    glm::uvec4 targetAndViewportDimensions{0U, 0U, 0U, 0U};
    // x: viewportWidthPixels, y: viewportHeightPixels, z: reserved, w: reserved.
    glm::uvec4 viewportExtentAndReserved{0U, 0U, 0U, 0U};
    // xy: sub-pixel Halton jitter in normalized device coordinates, zw: sub-pixel jitter in viewport pixels.
    glm::vec4 subPixelJitterNormalizedDeviceAndPixels{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(VisibilityCameraFrameUniforms) == 112U);
static_assert(alignof(VisibilityCameraFrameUniforms) == 16U);

} // namespace derivean::render::visibilityBuffer
