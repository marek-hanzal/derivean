#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include "surface-relief/schema/ShorelineBlendCornerSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

BlendedShorelineOverlayAttributes sampleLocalFlowGridAttributes(const LocalSurfaceFlowSnapshot& patch,
                                                                std::size_t southWestIndex, std::size_t southEastIndex,
                                                                std::size_t northWestIndex, std::size_t northEastIndex,
                                                                double weightEast, double weightSouth,
                                                                double& outPatchElevationMeters) noexcept {
    const std::array<std::size_t, 4U> cornerIndices{southWestIndex, southEastIndex, northWestIndex, northEastIndex};
    const std::array<double, 4U> cornerWeights{(1.0 - weightEast) * (1.0 - weightSouth),
                                               weightEast * (1.0 - weightSouth), (1.0 - weightEast) * weightSouth,
                                               weightEast * weightSouth};
    outPatchElevationMeters = cornerWeights[0U] * patch.surfaceElevationMeters[southWestIndex] +
                              cornerWeights[1U] * patch.surfaceElevationMeters[southEastIndex] +
                              cornerWeights[2U] * patch.surfaceElevationMeters[northWestIndex] +
                              cornerWeights[3U] * patch.surfaceElevationMeters[northEastIndex];
    const std::size_t expectedCells =
        static_cast<std::size_t>(patch.gridSideCells) * static_cast<std::size_t>(patch.gridSideCells);
    const auto interpolateField = [&](const std::vector<float>& field, float fallbackValue) noexcept -> float {
        if (field.size() < expectedCells) {
            return fallbackValue;
        }
        const double sum = cornerWeights[0U] * static_cast<double>(field[southWestIndex]) +
                           cornerWeights[1U] * static_cast<double>(field[southEastIndex]) +
                           cornerWeights[2U] * static_cast<double>(field[northWestIndex]) +
                           cornerWeights[3U] * static_cast<double>(field[northEastIndex]);
        return static_cast<float>(std::clamp(sum, 0.0, 1.0));
    };
    const float blendedWaveExposureFraction = interpolateField(patch.waveExposureFraction, 1.0f);
    const float blendedBreakingFoamFraction = interpolateField(patch.breakingFoamFraction, 0.0f);
    if (patch.mobileDepthMeters.size() < expectedCells) {
        double temperatureSum = 0.0;
        glm::vec3 albedoSum{0.0f, 0.0f, 0.0f};
        for (std::size_t corner = 0U; corner < 4U; ++corner) {
            temperatureSum +=
                cornerWeights[corner] * static_cast<double>(patch.temperatureKelvin[cornerIndices[corner]]);
            albedoSum += static_cast<float>(cornerWeights[corner]) * patch.matteAlbedoRgb[cornerIndices[corner]];
        }
        const float temperature = static_cast<float>(temperatureSum);
        return BlendedShorelineOverlayAttributes{
            .temperatureKelvin = temperature,
            .bulkTemperatureKelvin = temperature,
            .waveExposureFraction = blendedWaveExposureFraction,
            .shallowWaterBreakingFoamFraction = blendedBreakingFoamFraction,
            .matteAlbedoRgb = albedoSum,
        };
    }

    const bool isWaterFluid = patch.fluidKind == SurfaceFlowFluidKind::Water;
    const bool hasBulkTemperature = patch.bulkTemperatureKelvin.size() >= expectedCells;
    const bool hasLiquidFraction = patch.liquidMassFraction.size() >= expectedCells;
    const bool hasInitialWaterMask = patch.initialWaterMask.size() >= expectedCells;
    double wetElevationSum = 0.0, wetWeightSum = 0.0;
    bool allCornersWet = true;
    std::array<ShorelineBlendCornerSample, 4U> cornerSamples{};
    for (std::size_t corner = 0U; corner < 4U; ++corner) {
        const std::size_t cornerIndex = cornerIndices[corner];
        const float mobileDepthMeters = patch.mobileDepthMeters[cornerIndex];
        const bool cornerIsWet = mobileDepthMeters > 1.0e-3f;
        if (cornerIsWet) {
            wetElevationSum += cornerWeights[corner] * patch.surfaceElevationMeters[cornerIndex];
            wetWeightSum += cornerWeights[corner];
        }
        allCornersWet = allCornersWet && cornerIsWet;
        cornerSamples[corner] = ShorelineBlendCornerSample{
            .temperatureKelvin = patch.temperatureKelvin[cornerIndex],
            .bulkTemperatureKelvin =
                hasBulkTemperature ? patch.bulkTemperatureKelvin[cornerIndex] : patch.temperatureKelvin[cornerIndex],
            .liquidMassFraction = hasLiquidFraction ? patch.liquidMassFraction[cornerIndex] : 1.0f,
            .mobileDepthMeters = mobileDepthMeters,
            .matteAlbedoRgb = patch.matteAlbedoRgb[cornerIndex],
            .bilinearWeight = cornerWeights[corner],
            .wasInitiallyWater = hasInitialWaterMask ? (patch.initialWaterMask[cornerIndex] != 0U) : true,
        };
    }
    if (isWaterFluid && !allCornersWet && wetWeightSum > 1.0e-9) {
        outPatchElevationMeters = wetElevationSum / wetWeightSum;
    }
    BlendedShorelineOverlayAttributes result = blendFourCornerShorelineOverlayAttributes(cornerSamples, isWaterFluid);
    result.waveExposureFraction = blendedWaveExposureFraction;
    result.shallowWaterBreakingFoamFraction = blendedBreakingFoamFraction;
    return result;
}

bool projectDirectionOntoLocalFlowPatch(const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection,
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

bool chartBoundsOverlapLocalSurfaceFlow(const LocalSurfaceFlowSnapshot& patch, const SurfaceExplorer& explorer,
                                        double radiusMeters, glm::dvec2 minimumChartMeters,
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
    const double deltaEast =
        patchCenterChart.x - std::clamp(patchCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double deltaSouth =
        patchCenterChart.y - std::clamp(patchCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double boundingRadiusMeters = patch.halfExtentMeters + 2.0 * patch.cellSpacingMeters;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters);
}

bool sampleLocalSurfaceFlowOverlay(const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection,
                                   double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
                                   double& outElevationMeters, float& outTemperatureKelvin, glm::vec3& outAlbedoRgb,
                                   double filterWidthMeters, bool photometricAreaAverageOnly,
                                   double* flowOverlayBlendWeightOut, glm::vec3* flowOverlayPatchAlbedoOut,
                                   float* blendedMobileDepthMetersOut, float* blendedWaveExposureFractionOut,
                                   float* blendedBreakingFoamFractionOut) noexcept {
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
    const std::size_t maximumIndex = static_cast<std::size_t>(patch.gridSideCells - 1U);
    const std::size_t secondColumnIndex = std::min(firstColumnIndex + 1U, maximumIndex);
    const std::size_t secondRowIndex = std::min(firstRowIndex + 1U, maximumIndex);
    const std::size_t stride = patch.gridSideCells;
    const std::size_t southWestIndex = firstRowIndex * stride + firstColumnIndex;
    const std::size_t southEastIndex = firstRowIndex * stride + secondColumnIndex;
    const std::size_t northWestIndex = secondRowIndex * stride + firstColumnIndex;
    const std::size_t northEastIndex = secondRowIndex * stride + secondColumnIndex;
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        sampleLocalFlowGridAttributes(patch, southWestIndex, southEastIndex, northWestIndex, northEastIndex,
                                      continuousEast - static_cast<double>(firstColumnIndex),
                                      continuousSouth - static_cast<double>(firstRowIndex), patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
    if (patch.fluidKind == SurfaceFlowFluidKind::Magma) {
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            patch, surfaceDirection, filterWidthMeters, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, patchTemperature, patchAlbedo, false, photometricAreaAverageOnly));
    }
    const double radialClearance = patch.halfExtentMeters - radialDistance;
    double radialBlendWeight = 1.0;
    if (patch.edgeBlendMarginMeters > 0.0 && radialClearance < patch.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / patch.edgeBlendMarginMeters, 0.0, 1.0);
        radialBlendWeight =
            normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }
    const double blendWeight = resolveLocalFlowOverlayBlendWeight(patch, blended, radialBlendWeight);
    if (!(blendWeight > 0.0)) {
        return false;
    }
    double outerBaseElevation = baseElevationMeters;
    float outerBaseTemperature = baseTemperatureKelvin;
    glm::vec3 outerBaseAlbedo = baseAlbedoRgb;
    float outerCrustActivityWeight = 0.0f;
    if (patch.fluidKind == SurfaceFlowFluidKind::Magma && blendWeight < 1.0 &&
        static_cast<double>(blended.mobileDepthMeters) > magmaCrustMinimumDepthMeters) {
        const double outerBulkTemperatureKelvin =
            std::max(static_cast<double>(baseTemperatureKelvin), static_cast<double>(blended.bulkTemperatureKelvin));
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            patch, surfaceDirection, filterWidthMeters, outerBulkTemperatureKelvin,
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            outerBaseElevation, outerBaseTemperature, outerBaseAlbedo, true, photometricAreaAverageOnly, 0.0, 0.0, 0.0,
            &outerCrustActivityWeight));
    }
    const bool hasAnyWetWaterCorner =
        patch.fluidKind == SurfaceFlowFluidKind::Water && patch.mobileDepthMeters.size() >= stride * stride &&
        (patch.mobileDepthMeters[southWestIndex] > 1.0e-3f || patch.mobileDepthMeters[southEastIndex] > 1.0e-3f ||
         patch.mobileDepthMeters[northWestIndex] > 1.0e-3f || patch.mobileDepthMeters[northEastIndex] > 1.0e-3f);
    outElevationMeters = (hasAnyWetWaterCorner && !(blended.mobileDepthMeters > 0.0f))
                             ? outerBaseElevation
                             : (outerBaseElevation + blendWeight * (patchElevation - outerBaseElevation));
    outTemperatureKelvin =
        outerBaseTemperature + static_cast<float>(blendWeight) * (patchTemperature - outerBaseTemperature);
    outAlbedoRgb = outerBaseAlbedo + static_cast<float>(blendWeight) * (patchAlbedo - outerBaseAlbedo);
    const double clampedOuterCrustWeight = std::clamp(static_cast<double>(outerCrustActivityWeight), 0.0, 1.0);
    const double effectiveOverlayWeight = blendWeight + (1.0 - blendWeight) * clampedOuterCrustWeight;
    if (flowOverlayBlendWeightOut != nullptr) {
        *flowOverlayBlendWeightOut = effectiveOverlayWeight;
    }
    if (flowOverlayPatchAlbedoOut != nullptr) {
        *flowOverlayPatchAlbedoOut = effectiveOverlayWeight > 1.0e-6
                                         ? (outerBaseAlbedo + static_cast<float>(blendWeight / effectiveOverlayWeight) *
                                                                  (patchAlbedo - outerBaseAlbedo))
                                         : patchAlbedo;
    }
    if (blendedMobileDepthMetersOut != nullptr) {
        *blendedMobileDepthMetersOut = blended.mobileDepthMeters;
    }
    if (blendedWaveExposureFractionOut != nullptr) {
        *blendedWaveExposureFractionOut = blended.waveExposureFraction;
    }
    if (blendedBreakingFoamFractionOut != nullptr) {
        *blendedBreakingFoamFractionOut = blended.shallowWaterBreakingFoamFraction;
    }
    return true;
}

double sampleLocalSurfaceFlowMobileDepthMeters(const LocalSurfaceFlowSnapshot& patch,
                                               glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidLocalSurfaceFlowSnapshot(patch) || patch.ambientOnly || patch.mobileDepthMeters.empty()) {
        return 0.0;
    }
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return 0.0;
    }
    const double sideLimit = static_cast<double>(patch.gridSideCells) - 1.000001;
    const std::size_t columnIndex = static_cast<std::size_t>(
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, sideLimit));
    const std::size_t rowIndex = static_cast<std::size_t>(
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, sideLimit));
    const std::size_t index = rowIndex * static_cast<std::size_t>(patch.gridSideCells) + columnIndex;
    return index < patch.mobileDepthMeters.size() ? static_cast<double>(patch.mobileDepthMeters[index]) : 0.0;
}

} // namespace derivean::engine::surfaceExplorer
