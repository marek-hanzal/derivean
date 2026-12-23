#pragma once

#include "planet-surface/schema/PlanetWaterPassUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::world {

[[nodiscard]] inline PlanetWaterPassUniforms buildPlanetWaterPassUniforms(
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, bool hasOpaqueSceneCopies, const std::optional<SDL_Rect>& viewport,
    std::uint32_t waterSurfaceOffsetWords = 0U) noexcept {
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const glm::vec3 rawLookDirection = glm::vec3(explorerView.look);
    const float lookDirectionLength = glm::length(rawLookDirection);
    const glm::vec3 cameraLookUnit =
        lookDirectionLength > 1.0e-5f ? (rawLookDirection / lookDirectionLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;
    return PlanetWaterPassUniforms{
        .viewportOriginAndInverseDepthSize =
            {
                hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f,
                targetWidthPixels > 0U ? (1.0f / static_cast<float>(targetWidthPixels)) : 0.0f,
                targetHeightPixels > 0U ? (1.0f / static_cast<float>(targetHeightPixels)) : 0.0f,
            },
        .projectionNearFarAndOutputFlags =
            {
                nearPlaneMeters,
                farPlaneMeters,
                useLinearHdrPipeline ? 1.0f : 0.0f,
                hasOpaqueSceneCopies ? 1.0f : 0.0f,
            },
        .cameraLookChartAndReserved = {cameraLookUnit, 0.0f},
        .waterGeometryOffsets = {waterSurfaceOffsetWords, viewportWidthPixels, viewportHeightPixels, 0U},
    };
}

} // namespace derivean::render::world
