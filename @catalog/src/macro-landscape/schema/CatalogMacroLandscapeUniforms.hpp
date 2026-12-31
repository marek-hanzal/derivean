#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::catalog {

inline constexpr std::uint32_t catalogMacroHeightfieldDimension = 2048U;
inline constexpr std::uint32_t catalogMacroErosionCoarseDimension = 512U;
inline constexpr std::uint32_t catalogMacroErosionCoarseIterations = 64U;
inline constexpr std::uint32_t catalogMacroErosionFineIterations = 15U;
inline constexpr float catalogMacroDomainSpanMeters = 10000.0f;
inline constexpr std::uint32_t catalogMacroPatchQuadsPerSide = 16U;
inline constexpr std::uint32_t catalogMacroPatchGridPointsPerSide = 17U;
inline constexpr std::uint32_t catalogMacroPatchSurfaceVertexCount = 289U;
inline constexpr std::uint32_t catalogMacroPatchSkirtVertexCount = 64U;
// 256 surface quads (1536) + 64 outward skirts (384) + 64 inward skirts (384) = 2304 indices (hardware CULLMODE_BACK!).
inline constexpr std::uint32_t catalogMacroPatchTotalIndexCount = 2304U;
inline constexpr std::uint32_t catalogMacroRootGridSide = 8U;
inline constexpr std::uint32_t catalogMacroRootNodeCount = catalogMacroRootGridSide * catalogMacroRootGridSide;
inline constexpr std::uint32_t catalogMacroMaximumSubdivideLevel = 8U;
inline constexpr std::uint32_t catalogMacroSubdivideWorkgroupSize = 64U;
inline constexpr std::uint32_t catalogMacroMaximumQueueNodes = 16384U;
inline constexpr std::uint32_t catalogMacroMaximumLeafPatches = 16384U;
inline constexpr float catalogMacroNearPlaneMeters = 1.5f;

// Must match maximumChildrenForNextLevel in CatalogMacroSubdivideQuadtree.comp.slang.
inline constexpr std::array<std::uint32_t, catalogMacroMaximumSubdivideLevel> catalogMacroMaximumChildrenPerLevel{
    256U, 1024U, 4096U, 4608U, 4096U, 3072U, 2560U, 2048U,
};

inline constexpr std::array<std::uint32_t, catalogMacroMaximumSubdivideLevel + 1U>
    catalogMacroSubdivideWorkgroupCounts = []() constexpr {
        std::array<std::uint32_t, catalogMacroMaximumSubdivideLevel + 1U> counts{};
        counts[0U] =
            (catalogMacroRootNodeCount + catalogMacroSubdivideWorkgroupSize - 1U) / catalogMacroSubdivideWorkgroupSize;
        for (std::size_t levelIndex = 1U; levelIndex <= catalogMacroMaximumSubdivideLevel; ++levelIndex) {
            counts[levelIndex] =
                (catalogMacroMaximumChildrenPerLevel[levelIndex - 1U] + catalogMacroSubdivideWorkgroupSize - 1U) /
                catalogMacroSubdivideWorkgroupSize;
        }
        return counts;
    }();

static_assert([]() constexpr {
    std::uint32_t totalMaximumChildren = 0U;
    for (const std::uint32_t levelCapacity : catalogMacroMaximumChildrenPerLevel) {
        if (levelCapacity == 0U || (levelCapacity % 4U) != 0U || levelCapacity > catalogMacroMaximumQueueNodes) {
            return false;
        }
        totalMaximumChildren += levelCapacity;
    }
    const std::uint32_t worstCaseLeafPatches = catalogMacroRootNodeCount + 3U * (totalMaximumChildren / 4U);
    return worstCaseLeafPatches <= catalogMacroMaximumLeafPatches;
}());

// Matches Slang CatalogMacroLandscapeUniforms (320 bytes, 20 x 16B std140 aligned, zero bare float3).
struct alignas(16) CatalogMacroLandscapeUniforms {
    glm::vec4 cameraOriginAndVerticalHalfTangent{0.0f, 3200.0f, 7500.0f, 0.383864f};
    glm::vec4 cameraForwardAndExposureScale{0.0f, -0.35f, -0.93f, 0.96f};
    glm::vec4 cameraRightUnitAndAspectRatio{1.0f, 0.0f, 0.0f, 1.6f};
    glm::vec4 cameraUpUnitAndViewportHeightPixels{0.0f, 1.0f, 0.0f, 900.0f};
    glm::vec4 sunDirectionAndElevationSine{0.55f, 0.42f, 0.72f, 0.42f};
    glm::vec4 sunIrradianceOverPiAndWetness{1.15f, 1.05f, 0.92f, 0.0f};
    glm::vec4 skyZenithIrradianceAndClayEnabled{0.20f, 0.29f, 0.44f, 1.0f};
    glm::vec4 skyHorizonIrradianceAndNearPlaneMeters{0.34f, 0.38f, 0.43f, catalogMacroNearPlaneMeters};
    glm::vec4 groundBounceIrradianceAndTargetPixels{0.12f, 0.115f, 0.105f, 3.2f};
    glm::vec4 viewportOriginAndSizePixels{0.0f, 0.0f, 1148.0f, 900.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::uvec4 shadingAndBudgetFlags{1U, catalogMacroMaximumLeafPatches, catalogMacroMaximumSubdivideLevel, 0U};
    glm::vec4 aerialPerspectiveParameters{850.0f, 28000.0f, 0.32f, 0.0f};
    glm::vec4 sculptureTuningParameters{1.0f, 1.0f, 1.0f, 0.0f};
    glm::vec4 reservedParameters{0.0f, 0.0f, 0.0f, 0.0f};
};

// Matches Slang CatalogMacroSubdivideUniforms (16 bytes, std140).
struct alignas(16) CatalogMacroSubdivideUniforms {
    glm::uvec4 passModeLevelAndLimits{0U, 0U, catalogMacroMaximumSubdivideLevel, 0U};
};

// Matches Slang CatalogMacroErosionUniforms (32 bytes, 2 x 16B std140).
struct alignas(16) CatalogMacroErosionUniforms {
    glm::uvec4 passModeDimensionRegimeAndIteration{0U, catalogMacroErosionCoarseDimension, 0U, 0U};
    glm::vec4 cellSpacingAndRateScales{
        catalogMacroDomainSpanMeters / static_cast<float>(catalogMacroErosionCoarseDimension - 1U), 1.0f, 1.0f, 1.0f};
};

static_assert(sizeof(CatalogMacroLandscapeUniforms) == 320U && alignof(CatalogMacroLandscapeUniforms) == 16U);
static_assert(offsetof(CatalogMacroLandscapeUniforms, frustumPlanes) == 160U);
static_assert(offsetof(CatalogMacroLandscapeUniforms, shadingAndBudgetFlags) == 256U);
static_assert(sizeof(CatalogMacroSubdivideUniforms) == 16U && alignof(CatalogMacroSubdivideUniforms) == 16U);
static_assert(sizeof(CatalogMacroErosionUniforms) == 32U && alignof(CatalogMacroErosionUniforms) == 16U);

} // namespace derivean::catalog
