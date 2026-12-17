#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single-owner bilinear + crisp shoreline attribute sampler for a 2x2 cell neighborhood in LocalSurfaceFlowSnapshot.
[[nodiscard]] inline BlendedShorelineOverlayAttributes sampleLocalFlowGridAttributes(
    const LocalSurfaceFlowSnapshot& patch, std::size_t southWestIndex, std::size_t southEastIndex,
    std::size_t northWestIndex, std::size_t northEastIndex, double weightEast, double weightSouth,
    double& outPatchElevationMeters) noexcept {
    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightSouthEast = weightEast * (1.0 - weightSouth);
    const double weightNorthWest = (1.0 - weightEast) * weightSouth;
    const double weightNorthEast = weightEast * weightSouth;

    outPatchElevationMeters = weightSouthWest * patch.surfaceElevationMeters[southWestIndex] +
                              weightSouthEast * patch.surfaceElevationMeters[southEastIndex] +
                              weightNorthWest * patch.surfaceElevationMeters[northWestIndex] +
                              weightNorthEast * patch.surfaceElevationMeters[northEastIndex];

    const std::size_t expectedCells =
        static_cast<std::size_t>(patch.gridSideCells) * static_cast<std::size_t>(patch.gridSideCells);
    if (patch.mobileDepthMeters.size() < expectedCells) {
        const float temperature =
            static_cast<float>(weightSouthWest * static_cast<double>(patch.temperatureKelvin[southWestIndex]) +
                               weightSouthEast * static_cast<double>(patch.temperatureKelvin[southEastIndex]) +
                               weightNorthWest * static_cast<double>(patch.temperatureKelvin[northWestIndex]) +
                               weightNorthEast * static_cast<double>(patch.temperatureKelvin[northEastIndex]));
        const glm::vec3 albedo = static_cast<float>(weightSouthWest) * patch.matteAlbedoRgb[southWestIndex] +
                                 static_cast<float>(weightSouthEast) * patch.matteAlbedoRgb[southEastIndex] +
                                 static_cast<float>(weightNorthWest) * patch.matteAlbedoRgb[northWestIndex] +
                                 static_cast<float>(weightNorthEast) * patch.matteAlbedoRgb[northEastIndex];
        return BlendedShorelineOverlayAttributes{
            .temperatureKelvin = temperature,
            .bulkTemperatureKelvin = temperature,
            .liquidMassFraction = 0.0f,
            .mobileDepthMeters = 0.0f,
            .matteAlbedoRgb = albedo,
        };
    }

    const bool hasBulkTemperature = patch.bulkTemperatureKelvin.size() >= expectedCells;
    const bool hasLiquidFraction = patch.liquidMassFraction.size() >= expectedCells;
    const auto makeCornerSample = [&](std::size_t cornerIndex, double cornerWeight) noexcept {
        return ShorelineBlendCornerSample{
            .temperatureKelvin = patch.temperatureKelvin[cornerIndex],
            .bulkTemperatureKelvin =
                hasBulkTemperature ? patch.bulkTemperatureKelvin[cornerIndex] : patch.temperatureKelvin[cornerIndex],
            .liquidMassFraction = hasLiquidFraction ? patch.liquidMassFraction[cornerIndex] : 1.0f,
            .mobileDepthMeters = patch.mobileDepthMeters[cornerIndex],
            .matteAlbedoRgb = patch.matteAlbedoRgb[cornerIndex],
            .bilinearWeight = cornerWeight,
        };
    };
    return blendFourCornerShorelineOverlayAttributes({{
        makeCornerSample(southWestIndex, weightSouthWest),
        makeCornerSample(southEastIndex, weightSouthEast),
        makeCornerSample(northWestIndex, weightNorthWest),
        makeCornerSample(northEastIndex, weightNorthEast),
    }});
}

// Evaluates the world-fixed basaltic magma-ocean crust modulation for an already-interpolated local flow point.
// Activates strictly when the snapshot carries valid silicate melting bounds and genuine molten fluid depth/melt;
// returns false (exact 0.000000 perturbation) on synthetic test grids without melting bounds or on dry solid rock.
[[nodiscard]] inline bool applyMagmaOceanCrustToFlowOverlay(const LocalSurfaceFlowSnapshot& patch,
                                                            glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                            double bulkTemperatureKelvin, double mobileDepthMeters,
                                                            double liquidMassFraction, double& elevationMetersInOut,
                                                            float& temperatureKelvinInOut,
                                                            glm::vec3& matteAlbedoRgbInOut,
                                                            bool assumeGlobalOceanDepthAndMelt = false) noexcept {
    if (patch.useUniformAmbientShaderCooling || !hasValidAmbientMoltenSkinParameters(patch) ||
        !(patch.planetRadiusMeters > 0.0)) {
        return false;
    }
    if (!assumeGlobalOceanDepthAndMelt && !(mobileDepthMeters > magmaCrustMinimumDepthMeters)) {
        return false;
    }
    const double directionLength = glm::length(surfaceDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.5)) {
        return false;
    }
    const MagmaOceanCrustQuery crustQuery{
        .surfaceDirectionUnit = surfaceDirectionUnit / directionLength,
        .planetRadiusMeters = patch.planetRadiusMeters,
        .bulkTemperatureKelvin = bulkTemperatureKelvin,
        .solidusTemperatureKelvin = patch.ambientSkinSolidusKelvin,
        .liquidusTemperatureKelvin = patch.ambientSkinLiquidusKelvin,
        .mobileDepthMeters = mobileDepthMeters,
        .liquidMassFraction = liquidMassFraction,
        .meltPercolationThreshold = patch.ambientSkinPercolationThreshold,
        .elapsedSeconds = patch.sessionElapsedSeconds,
        .filterWidthMeters = filterWidthMeters,
        .worldCrustSeed = patch.worldCrustSeed,
        .assumeGlobalOceanDepthAndMelt = assumeGlobalOceanDepthAndMelt,
    };
    const MagmaOceanCrustSample crust = evaluateMagmaOceanCrust(crustQuery, matteAlbedoRgbInOut);
    if (!(crust.crustActivityWeight > 1.0e-5f)) {
        return false;
    }
    elevationMetersInOut += crust.elevationDeltaMeters;
    temperatureKelvinInOut = crust.surfaceTemperatureKelvin;
    matteAlbedoRgbInOut = crust.matteAlbedoRgb;
    return true;
}

// Projects a unit world-space surface direction onto the local flow patch's gnomonic tangent coordinates.
// Fast single dot-product reject skips 99.9% of distant chunks outside the 256 m x 256 m patch.
[[nodiscard]] inline bool projectDirectionOntoLocalFlowPatch(const LocalSurfaceFlowSnapshot& patch,
                                                             glm::dvec3 surfaceDirection,
                                                             glm::dvec2& localMetersOut) noexcept {
    const double normalDot = glm::dot(surfaceDirection, patch.centerDirectionUnit);
    if (normalDot < patch.minimumNormalDot || normalDot <= 0.0) {
        return false;
    }
    const double scale = patch.planetRadiusMeters / normalDot;
    const double localEast = glm::dot(surfaceDirection, patch.eastAxisUnit) * scale;
    const double localSouth = glm::dot(surfaceDirection, patch.southAxisUnit) * scale;
    if (std::abs(localEast) >= patch.halfExtentMeters || std::abs(localSouth) >= patch.halfExtentMeters) {
        return false;
    }
    localMetersOut = {localEast, localSouth};
    return true;
}

// Conservative 2D circle-vs-AABB overlap test in the explorer's tangent chart coordinates.
// Determines in O(1) whether a surface chunk or collision tile can touch the active dynamic flow patch.
[[nodiscard]] inline bool chartBoundsOverlapLocalSurfaceFlow(const LocalSurfaceFlowSnapshot& patch,
                                                             const SurfaceExplorer& explorer, double radiusMeters,
                                                             glm::dvec2 minimumChartMeters,
                                                             glm::dvec2 maximumChartMeters) noexcept {
    const double centerUpDot = glm::dot(patch.centerDirectionUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const glm::dvec2 patchCenterChart{
        glm::dot(patch.centerDirectionUnit, explorer.east) * scale,
        glm::dot(patch.centerDirectionUnit, explorer.south) * scale,
    };
    const double closestEast = std::clamp(patchCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double closestSouth = std::clamp(patchCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double deltaEast = patchCenterChart.x - closestEast;
    const double deltaSouth = patchCenterChart.y - closestSouth;
    const double boundingRadiusMeters = patch.halfExtentMeters + 2.0 * patch.cellSpacingMeters;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters);
}

// Bilinearly interpolates authoritative dynamic surface-flow elevation, temperature, and strictly matte
// diffuse albedo onto any 0.25 m voxel coordinate, preserving crisp 0.5 m wet/dry shoreline separation and
// composing the world-fixed basaltic magma-ocean crust so Jolt collision, HUD, and chunks agree identically.
[[nodiscard]] inline bool sampleLocalSurfaceFlowOverlay(const LocalSurfaceFlowSnapshot& patch,
                                                        glm::dvec3 surfaceDirection, double baseElevationMeters,
                                                        float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
                                                        double& outElevationMeters, float& outTemperatureKelvin,
                                                        glm::vec3& outAlbedoRgb,
                                                        double filterWidthMeters = 0.25) noexcept {
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return false;
    }

    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= patch.halfExtentMeters) {
        return false;
    }

    const double side = static_cast<double>(patch.gridSideCells);
    const double continuousEast =
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth =
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t firstColumnIndex = static_cast<std::size_t>(continuousEast);
    const std::size_t firstRowIndex = static_cast<std::size_t>(continuousSouth);
    const std::size_t secondColumnIndex =
        std::min(firstColumnIndex + 1U, static_cast<std::size_t>(patch.gridSideCells - 1U));
    const std::size_t secondRowIndex = std::min(firstRowIndex + 1U, static_cast<std::size_t>(patch.gridSideCells - 1U));
    const std::size_t stride = patch.gridSideCells;

    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended = sampleLocalFlowGridAttributes(
        patch, firstRowIndex * stride + firstColumnIndex, firstRowIndex * stride + secondColumnIndex,
        secondRowIndex * stride + firstColumnIndex, secondRowIndex * stride + secondColumnIndex,
        continuousEast - static_cast<double>(firstColumnIndex), continuousSouth - static_cast<double>(firstRowIndex),
        patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;

    static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
        patch, surfaceDirection, filterWidthMeters, static_cast<double>(blended.bulkTemperatureKelvin),
        static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction), patchElevation,
        patchTemperature, patchAlbedo, false));

    const double radialClearance = patch.halfExtentMeters - radialDistance;
    double blendWeight = 1.0;
    if (patch.edgeBlendMarginMeters > 0.0 && radialClearance < patch.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / patch.edgeBlendMarginMeters, 0.0, 1.0);
        blendWeight = normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }

    double outerBaseElevation = baseElevationMeters;
    float outerBaseTemperature = baseTemperatureKelvin;
    glm::vec3 outerBaseAlbedo = baseAlbedoRgb;
    if (blendWeight < 1.0 && static_cast<double>(blended.mobileDepthMeters) > magmaCrustMinimumDepthMeters) {
        const double outerBulkTemperatureKelvin =
            std::max(static_cast<double>(baseTemperatureKelvin), static_cast<double>(blended.bulkTemperatureKelvin));
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(patch, surfaceDirection, filterWidthMeters,
                                                            outerBulkTemperatureKelvin, 1.0, 1.0, outerBaseElevation,
                                                            outerBaseTemperature, outerBaseAlbedo, true));
    }

    outElevationMeters = outerBaseElevation + blendWeight * (patchElevation - outerBaseElevation);
    outTemperatureKelvin =
        outerBaseTemperature + static_cast<float>(blendWeight) * (patchTemperature - outerBaseTemperature);
    outAlbedoRgb = outerBaseAlbedo + static_cast<float>(blendWeight) * (patchAlbedo - outerBaseAlbedo);
    return true;
}

[[nodiscard]] inline double sampleLocalSurfaceFlowMobileDepthMeters(const LocalSurfaceFlowSnapshot& patch,
                                                                    glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidLocalSurfaceFlowSnapshot(patch) || patch.ambientOnly || patch.mobileDepthMeters.empty()) {
        return 0.0;
    }
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return 0.0;
    }
    const double side = static_cast<double>(patch.gridSideCells);
    const std::size_t columnIndex = static_cast<std::size_t>(
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, side - 1.000001));
    const std::size_t rowIndex = static_cast<std::size_t>(
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, side - 1.000001));
    const std::size_t index = rowIndex * static_cast<std::size_t>(patch.gridSideCells) + columnIndex;
    return index < patch.mobileDepthMeters.size() ? static_cast<double>(patch.mobileDepthMeters[index]) : 0.0;
}

} // namespace derivean::engine::surfaceExplorer
