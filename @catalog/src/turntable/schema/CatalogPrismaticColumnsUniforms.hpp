#pragma once

#include "specimen/schema/CatalogSpecimenGeologicalUniforms.hpp"
#include "turntable/schema/CatalogTurntableFrameUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/ext/matrix_clip_space.hpp>
#include <glm/ext/matrix_transform.hpp>
#include <glm/geometric.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::catalog {

inline constexpr std::uint32_t catalogPrismaticShadowMapResolution = 2048U;
inline constexpr float catalogPrismaticNearPlaneMeters = 0.08f;

// Matches Slang CatalogPrismaticColumnsUniforms (112 bytes, 7 x 16B std140).
struct alignas(16) CatalogPrismaticColumnsUniforms {
    glm::mat4 shadowViewProjection{1.0f};
    glm::vec4 shadowParametersAndNearPlane{0.0014f, 0.032f, 2048.0f, catalogPrismaticNearPlaneMeters};
    glm::ivec4 cellGridOriginAndDimensions{-18, -22, 38, 45};
    glm::uvec4 capacityAndReserved{1024U, 0U, 0U, 0U};
};

static_assert(sizeof(CatalogPrismaticColumnsUniforms) == 112U && alignof(CatalogPrismaticColumnsUniforms) == 16U);

[[nodiscard]] inline CatalogPrismaticColumnsUniforms buildCatalogPrismaticColumnsUniforms(
    const CatalogTurntableFrameUniforms& frameUniforms, const CatalogSpecimenGeologicalUniforms& geologicalUniforms,
    std::uint32_t columnCapacity) noexcept {
    const glm::vec3 rawSunDirection{frameUniforms.sunDirectionAndElevationSine};
    const float sunLength = glm::length(rawSunDirection);
    const glm::vec3 sunDirectionUnit =
        sunLength > 1.0e-5f ? (rawSunDirection / sunLength) : glm::normalize(glm::vec3{0.55f, 0.60f, 0.58f});
    const glm::vec3 clusterCenter{0.0f, 5.2f, 0.0f};
    const glm::vec3 lightEye = clusterCenter + sunDirectionUnit * 32.0f;
    const glm::vec3 referenceUp =
        std::abs(sunDirectionUnit.y) > 0.96f ? glm::vec3{0.0f, 0.0f, 1.0f} : glm::vec3{0.0f, 1.0f, 0.0f};
    const glm::mat4 lightView = glm::lookAtRH(lightEye, clusterCenter, referenceUp);
    const glm::mat4 lightProjection = glm::orthoRH_ZO(-18.0f, 18.0f, -18.0f, 18.0f, 2.0f, 68.0f);

    const float cellRadiusMeters = std::clamp(geologicalUniforms.recipe.pass4ColumnarCooling.y, 0.25f, 1.10f);
    const float cellSpacingMeters = cellRadiusMeters * 1.94f;
    const float inverseSpacing = 1.0f / std::max(cellSpacingMeters, 0.20f);
    const float anchorEastCycles =
        static_cast<float>(geologicalUniforms.grid.anchorWorldWholeMetersAndSeedLow.x) * inverseSpacing;
    const float anchorSouthCycles =
        static_cast<float>(geologicalUniforms.grid.anchorWorldWholeMetersAndSeedLow.z) * inverseSpacing;
    const float originCoolingEast = anchorEastCycles - std::floor(anchorEastCycles);
    const float originCoolingSouth = anchorSouthCycles - std::floor(anchorSouthCycles);

    constexpr float hexagonalRowHeight = 0.8660254f;
    const float halfExtentMeters =
        std::max(frameUniforms.specimenHalfExtentsAndDetailScale.x, frameUniforms.specimenHalfExtentsAndDetailScale.z) +
        6.5f;
    const int halfColumns = static_cast<int>(std::ceil(halfExtentMeters * inverseSpacing)) + 2;
    const int halfRows = static_cast<int>(std::ceil(halfExtentMeters * inverseSpacing / hexagonalRowHeight)) + 2;
    const int centerColumn = static_cast<int>(std::floor(originCoolingEast));
    const int centerRow = static_cast<int>(std::floor(originCoolingSouth / hexagonalRowHeight));

    return CatalogPrismaticColumnsUniforms{
        .shadowViewProjection = lightProjection * lightView,
        .shadowParametersAndNearPlane = {0.0014f, 0.032f, static_cast<float>(catalogPrismaticShadowMapResolution),
                                         catalogPrismaticNearPlaneMeters},
        .cellGridOriginAndDimensions = {centerColumn - halfColumns, centerRow - halfRows, halfColumns * 2 + 1,
                                        halfRows * 2 + 1},
        .capacityAndReserved = {columnCapacity, 0U, 0U, 0U},
    };
}

} // namespace derivean::catalog
