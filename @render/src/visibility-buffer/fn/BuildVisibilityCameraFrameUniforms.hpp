#pragma once

#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::visibilityBuffer {

// Computes the eye-relative perspective ray basis matching glm::lookAt(0, view.look, viewUp) and
// computeReversedZProjectionMatrix(verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters),
// optionally carrying exact sub-pixel Halton jitter synchronized with jittered hardware rasterization.
[[nodiscard]] inline VisibilityCameraFrameUniforms buildVisibilityCameraFrameUniforms(
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, const glm::dvec3& cameraViewUp,
    float verticalFieldOfViewRadians, float aspectRatio, float nearPlaneMeters, float farPlaneMeters,
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels, const std::optional<SDL_Rect>& viewport,
    glm::vec2 subPixelJitterNormalizedDevice = {0.0f, 0.0f}, glm::vec2 subPixelJitterPixels = {0.0f, 0.0f}) noexcept {
    const glm::vec3 viewLookUnit = glm::normalize(glm::vec3(explorerView.look));
    const glm::vec3 viewRightUnit = glm::normalize(glm::cross(viewLookUnit, glm::vec3(cameraViewUp)));
    const glm::vec3 viewTrueUpUnit = glm::cross(viewRightUnit, viewLookUnit);

    const float clampedFieldOfView = std::max(verticalFieldOfViewRadians, 0.05f);
    const float clampedAspectRatio = std::clamp(aspectRatio, 0.25f, 8.0f);
    const float tangentHalfVertical = std::tan(0.5f * clampedFieldOfView);
    const float tangentHalfHorizontal = tangentHalfVertical * clampedAspectRatio;

    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t viewportOriginX = hasCustomViewport ? static_cast<std::uint32_t>(std::max(viewport->x, 0)) : 0U;
    const std::uint32_t viewportOriginY = hasCustomViewport ? static_cast<std::uint32_t>(std::max(viewport->y, 0)) : 0U;
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;

    return VisibilityCameraFrameUniforms{
        .viewLookAndNearPlaneMeters = {viewLookUnit, nearPlaneMeters},
        .viewRightScaledAndFarPlaneMeters = {viewRightUnit * tangentHalfHorizontal, farPlaneMeters},
        .viewUpScaledAndReserved = {viewTrueUpUnit * tangentHalfVertical, 0.0f},
        .viewportOriginAndInverseSize =
            {
                static_cast<float>(viewportOriginX),
                static_cast<float>(viewportOriginY),
                viewportWidthPixels > 0U ? (1.0f / static_cast<float>(viewportWidthPixels)) : 0.0f,
                viewportHeightPixels > 0U ? (1.0f / static_cast<float>(viewportHeightPixels)) : 0.0f,
            },
        .targetAndViewportDimensions =
            {
                targetWidthPixels,
                targetHeightPixels,
                viewportOriginX,
                viewportOriginY,
            },
        .viewportExtentAndReserved =
            {
                viewportWidthPixels,
                viewportHeightPixels,
                0U,
                0U,
            },
        .subPixelJitterNormalizedDeviceAndPixels =
            {
                subPixelJitterNormalizedDevice.x,
                subPixelJitterNormalizedDevice.y,
                subPixelJitterPixels.x,
                subPixelJitterPixels.y,
            },
    };
}

} // namespace derivean::render::visibilityBuffer
