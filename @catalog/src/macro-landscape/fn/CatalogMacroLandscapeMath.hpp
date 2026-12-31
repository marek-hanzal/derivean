#pragma once

#include "macro-landscape/schema/CatalogMacroLandscapeUniforms.hpp"
#include "macro-landscape/schema/CatalogMacroQuadtreeSignature.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"
#include "turntable/fn/CatalogLightingMath.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::catalog {

[[nodiscard]] inline std::array<glm::vec4, 6U> buildMacroPerspectiveFrustumPlanes(const CatalogCameraBasis& basis,
                                                                                  float verticalHalfTangent,
                                                                                  float aspectRatio,
                                                                                  float nearPlaneMeters,
                                                                                  float farPlaneMeters) noexcept {
    const float horizontalHalfTangent = verticalHalfTangent * aspectRatio;
    const auto makePlane = [&](const glm::vec3& rawNormal, const glm::vec3& pointOnPlane) noexcept -> glm::vec4 {
        const glm::vec3 unitNormal = glm::normalize(rawNormal);
        return glm::vec4(unitNormal, -glm::dot(unitNormal, pointOnPlane));
    };
    return {{
        makePlane(basis.forwardUnit, basis.originMeters + basis.forwardUnit * nearPlaneMeters),
        makePlane(-basis.forwardUnit, basis.originMeters + basis.forwardUnit * farPlaneMeters),
        makePlane(basis.rightUnit + basis.forwardUnit * horizontalHalfTangent, basis.originMeters),
        makePlane(-basis.rightUnit + basis.forwardUnit * horizontalHalfTangent, basis.originMeters),
        makePlane(basis.upUnit + basis.forwardUnit * verticalHalfTangent, basis.originMeters),
        makePlane(-basis.upUnit + basis.forwardUnit * verticalHalfTangent, basis.originMeters),
    }};
}

[[nodiscard]] inline CatalogMacroLandscapeUniforms packCatalogMacroLandscapeUniforms(
    const CatalogCameraState& camera, const CatalogLightingState& lighting, float viewportOriginX,
    float viewportOriginY, float viewportWidthPixels, float viewportHeightPixels,
    std::uint32_t macroReliefRegimeIndex = 0U) noexcept {
    const CatalogCameraBasis cameraBasis = computeCatalogCameraBasis(camera);
    const CatalogStudioLightingRig lightingRig = evaluateCatalogStudioLightingRig(lighting);

    const float safeWidth = std::max(viewportWidthPixels, 1.0f);
    const float safeHeight = std::max(viewportHeightPixels, 1.0f);
    const float aspectRatio = safeWidth / safeHeight;
    const float verticalHalfTangent = std::tan(0.5f * camera.verticalFieldOfViewRadians);

    // Keep angular quad density invariant across standard 1440x900 and 2x Retina 2880x1800 viewports so Retina holds
    // 60+ FPS and never saturates per-level quadtree capacities while preserving crisp ridge and silhouette geometry.
    const float targetQuadPixels = std::max(safeHeight * (7.2f / 900.0f), 4.0f);

    return CatalogMacroLandscapeUniforms{
        .cameraOriginAndVerticalHalfTangent = {cameraBasis.originMeters, verticalHalfTangent},
        .cameraForwardAndExposureScale = {cameraBasis.forwardUnit, lighting.cameraExposureScale},
        .cameraRightUnitAndAspectRatio = {cameraBasis.rightUnit, aspectRatio},
        .cameraUpUnitAndViewportHeightPixels = {cameraBasis.upUnit, safeHeight},
        .sunDirectionAndElevationSine = {lightingRig.sunDirectionUnit, lightingRig.sunElevationSine},
        .sunIrradianceOverPiAndWetness = {lightingRig.sunIrradianceOverPi,
                                          std::clamp(lighting.surfaceWetness, 0.0f, 1.0f)},
        .skyZenithIrradianceAndClayEnabled = {lightingRig.skyZenithIrradiance, lighting.clayGeometryMode ? 1.0f : 0.0f},
        .skyHorizonIrradianceAndNearPlaneMeters = {lightingRig.skyHorizonIrradiance, catalogMacroNearPlaneMeters},
        .groundBounceIrradianceAndTargetPixels = {lightingRig.groundBounceIrradiance, targetQuadPixels},
        .viewportOriginAndSizePixels = {viewportOriginX, viewportOriginY, safeWidth, safeHeight},
        .frustumPlanes = buildMacroPerspectiveFrustumPlanes(cameraBasis, verticalHalfTangent, aspectRatio,
                                                            catalogMacroNearPlaneMeters, 34000.0f),
        .shadingAndBudgetFlags = {lighting.clayGeometryMode ? 1U : 0U, catalogMacroMaximumLeafPatches,
                                  catalogMacroMaximumSubdivideLevel, macroReliefRegimeIndex},
        .aerialPerspectiveParameters = {850.0f, 28000.0f, 0.30f, 0.0f},
        .sculptureTuningParameters = {1.0f, 1.0f, 1.0f, 0.0f},
        .reservedParameters = {0.0f, 0.0f, 0.0f, 0.0f},
    };
}

[[nodiscard]] inline CatalogMacroQuadtreeSignature buildCatalogMacroQuadtreeSignature(
    const CatalogMacroLandscapeUniforms& macroUniforms, std::uint64_t elevationCacheRevision,
    std::uint64_t hotReloadGeneration) noexcept {
    return CatalogMacroQuadtreeSignature{
        .cameraOriginAndVerticalHalfTangent = macroUniforms.cameraOriginAndVerticalHalfTangent,
        .cameraForwardUnit =
            glm::vec3{macroUniforms.cameraForwardAndExposureScale.x, macroUniforms.cameraForwardAndExposureScale.y,
                      macroUniforms.cameraForwardAndExposureScale.z},
        .cameraRightUnitAndAspectRatio = macroUniforms.cameraRightUnitAndAspectRatio,
        .cameraUpUnitAndViewportHeightPixels = macroUniforms.cameraUpUnitAndViewportHeightPixels,
        .viewportOriginAndSizePixels = macroUniforms.viewportOriginAndSizePixels,
        .frustumPlanes = macroUniforms.frustumPlanes,
        .sculptureTuningParameters = macroUniforms.sculptureTuningParameters,
        .nearPlaneMeters = macroUniforms.skyHorizonIrradianceAndNearPlaneMeters.w,
        .targetQuadPixels = macroUniforms.groundBounceIrradianceAndTargetPixels.w,
        .maximumLeafPatches = macroUniforms.shadingAndBudgetFlags.y,
        .maximumSubdivideLevel = macroUniforms.shadingAndBudgetFlags.z,
        .macroReliefRegimeIndex = macroUniforms.shadingAndBudgetFlags.w,
        .elevationCacheRevision = elevationCacheRevision,
        .hotReloadGeneration = hotReloadGeneration,
    };
}

// Generates the 2,304-index uint16 patch topology: 16x16 upward CCW surface quads plus double-sided (outward + inward)
// perimeter skirts so hardware backface culling accelerates terrain rendering while sealing convex & concave cliffs.
[[nodiscard]] inline std::array<std::uint16_t, catalogMacroPatchTotalIndexCount>
buildCatalogMacroPatchIndexTable() noexcept {
    std::array<std::uint16_t, catalogMacroPatchTotalIndexCount> indices{};
    std::uint32_t writeCursor = 0U;
    const auto emitQuadTriangles = [&](std::uint32_t corner00, std::uint32_t corner10, std::uint32_t corner01,
                                       std::uint32_t corner11) noexcept {
        indices[writeCursor++] = static_cast<std::uint16_t>(corner00);
        indices[writeCursor++] = static_cast<std::uint16_t>(corner01);
        indices[writeCursor++] = static_cast<std::uint16_t>(corner10);
        indices[writeCursor++] = static_cast<std::uint16_t>(corner10);
        indices[writeCursor++] = static_cast<std::uint16_t>(corner01);
        indices[writeCursor++] = static_cast<std::uint16_t>(corner11);
    };

    for (std::uint32_t rowIndex = 0U; rowIndex < catalogMacroPatchQuadsPerSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < catalogMacroPatchQuadsPerSide; ++columnIndex) {
            const std::uint32_t baseVertex = rowIndex * catalogMacroPatchGridPointsPerSide + columnIndex;
            emitQuadTriangles(baseVertex, baseVertex + 1U, baseVertex + catalogMacroPatchGridPointsPerSide,
                              baseVertex + catalogMacroPatchGridPointsPerSide + 1U);
        }
    }

    const auto resolvePerimeterTopVertex = [](std::uint32_t ringIndex) noexcept -> std::uint32_t {
        constexpr std::uint32_t side = catalogMacroPatchQuadsPerSide;
        constexpr std::uint32_t stride = catalogMacroPatchGridPointsPerSide;
        const std::uint32_t edgeQuarter = ringIndex / side;
        const std::uint32_t edgeStep = ringIndex % side;
        if (edgeQuarter == 0U) {
            return edgeStep;
        }
        if (edgeQuarter == 1U) {
            return edgeStep * stride + side;
        }
        if (edgeQuarter == 2U) {
            return side * stride + (side - edgeStep);
        }
        return (side - edgeStep) * stride;
    };

    for (std::uint32_t ringIndex = 0U; ringIndex < catalogMacroPatchSkirtVertexCount; ++ringIndex) {
        const std::uint32_t nextRingIndex = (ringIndex + 1U) % catalogMacroPatchSkirtVertexCount;
        const std::uint32_t topStart = resolvePerimeterTopVertex(ringIndex);
        const std::uint32_t topEnd = resolvePerimeterTopVertex(nextRingIndex);
        const std::uint32_t bottomStart = catalogMacroPatchSurfaceVertexCount + ringIndex;
        const std::uint32_t bottomEnd = catalogMacroPatchSurfaceVertexCount + nextRingIndex;
        // Outward-facing skirt quad (seals concave T-junction gaps).
        indices[writeCursor++] = static_cast<std::uint16_t>(topStart);
        indices[writeCursor++] = static_cast<std::uint16_t>(topEnd);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomStart);
        indices[writeCursor++] = static_cast<std::uint16_t>(topEnd);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomEnd);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomStart);
        // Inward-facing skirt quad (seals convex steep cliff-brow T-junction gaps under hardware CULLMODE_BACK).
        indices[writeCursor++] = static_cast<std::uint16_t>(topStart);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomStart);
        indices[writeCursor++] = static_cast<std::uint16_t>(topEnd);
        indices[writeCursor++] = static_cast<std::uint16_t>(topEnd);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomStart);
        indices[writeCursor++] = static_cast<std::uint16_t>(bottomEnd);
    }

    return indices;
}

} // namespace derivean::catalog
