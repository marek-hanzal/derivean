#pragma once

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::catalog {

// Exact camera, viewport, frustum, subdivision budget, and cache-generation signature for reusing GPU quadtree output.
struct CatalogMacroQuadtreeSignature {
    glm::vec4 cameraOriginAndVerticalHalfTangent{0.0f};
    glm::vec3 cameraForwardUnit{0.0f};
    glm::vec4 cameraRightUnitAndAspectRatio{0.0f};
    glm::vec4 cameraUpUnitAndViewportHeightPixels{0.0f};
    glm::vec4 viewportOriginAndSizePixels{0.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 sculptureTuningParameters{0.0f};
    float nearPlaneMeters = 0.0f;
    float targetQuadPixels = 0.0f;
    std::uint32_t maximumLeafPatches = 0U;
    std::uint32_t maximumSubdivideLevel = 0U;
    std::uint32_t macroReliefRegimeIndex = 0U;
    std::uint64_t elevationCacheRevision = 0U;
    std::uint64_t hotReloadGeneration = 0U;

    [[nodiscard]] bool operator==(const CatalogMacroQuadtreeSignature&) const = default;
};

} // namespace derivean::catalog
