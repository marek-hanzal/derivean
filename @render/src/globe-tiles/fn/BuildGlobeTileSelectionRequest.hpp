#pragma once

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/schema/CameraState.hpp"
#include "camera/schema/OrbitalBasis.hpp"
#include "globe-tiles/schema/GlobeTileSelectionRequest.hpp"

#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::render::world {

[[nodiscard]] inline GlobeTileSelectionRequest buildGlobeTileSelectionRequest(
    const engine::camera::CameraState& clampedCamera, const engine::camera::OrbitalBasis& orbitalBasis,
    float viewportAspectRatio, double tangentHalfFieldOfView, float globeRadius, const glm::vec2& mapScale,
    const std::optional<SDL_Rect>& viewport) noexcept {
    const std::uint32_t viewportHeightPixels =
        (viewport && viewport->h > 0) ? static_cast<std::uint32_t>(viewport->h) : 1080U;
    const std::uint32_t viewportWidthPixels =
        (viewport && viewport->w > 0)
            ? static_cast<std::uint32_t>(viewport->w)
            : std::max<std::uint32_t>(1U, static_cast<std::uint32_t>(
                                              std::lround(static_cast<double>(viewportHeightPixels) *
                                                          std::max(static_cast<double>(viewportAspectRatio), 0.25))));
    return GlobeTileSelectionRequest{
        .flatMapEnabled = clampedCamera.orbitalFlatMapEnabled,
        .cameraPositionUnits = orbitalBasis.backDirection * static_cast<double>(clampedCamera.orbitalDistanceUnits),
        .cameraRightDirection = orbitalBasis.rightDirection,
        .cameraUpDirection = orbitalBasis.upDirection,
        .cameraForwardDirection = -orbitalBasis.backDirection,
        .globeRadiusUnits = globeRadius > 0.0f ? static_cast<double>(globeRadius)
                                               : static_cast<double>(engine::camera::orbitalGlobeRenderRadius),
        .viewportAspectRatio = std::max(static_cast<double>(viewportAspectRatio), 0.25),
        .tangentHalfFieldOfView = tangentHalfFieldOfView,
        .flatCenterLongitudeRadians = static_cast<double>(clampedCamera.orbitalFlatCenterLongitudeRadians),
        .flatCenterLatitudeRadians = static_cast<double>(clampedCamera.orbitalFlatCenterLatitudeRadians),
        .flatMapClipScale = glm::dvec2{mapScale.x, mapScale.y},
        .viewportWidthPixels = viewportWidthPixels,
        .viewportHeightPixels = viewportHeightPixels,
    };
}

} // namespace derivean::render::world
