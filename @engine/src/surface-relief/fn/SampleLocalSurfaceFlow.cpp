#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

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

bool sampleLocalSurfaceFlowOverlay(
    const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection, double baseElevationMeters,
    float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb, double& outElevationMeters, float& outTemperatureKelvin,
    glm::vec3& outAlbedoRgb, double filterWidthMeters, bool photometricAreaAverageOnly,
    double* flowOverlayBlendWeightOut, glm::vec3* flowOverlayPatchAlbedoOut, float* blendedMobileDepthMetersOut,
    float* blendedWaveExposureFractionOut, float* blendedBreakingFoamFractionOut,
    float* blendedSurfaceVelocityEastMetersPerSecondOut, float* blendedSurfaceVelocitySouthMetersPerSecondOut,
    float* blendedMoltenPlateWeightOut, float* blendedMoltenBulkTemperatureKelvinOut,
    float* blendedMagmaLiquidMassFractionOut, bool* hasAuthoritativeMagmaLiquidFractionOut,
    double* patchOverlayBlendWeightOut) noexcept {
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
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended = sampleLocalFlowGridAttributes(
        patch, firstRowIndex * stride + firstColumnIndex, firstRowIndex * stride + secondColumnIndex,
        secondRowIndex * stride + firstColumnIndex, secondRowIndex * stride + secondColumnIndex,
        continuousEast - static_cast<double>(firstColumnIndex), continuousSouth - static_cast<double>(firstRowIndex),
        patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
    float patchMoltenPlateWeight = 0.0f;
    if (patch.fluidKind == SurfaceFlowFluidKind::Magma) {
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            patch, surfaceDirection, filterWidthMeters, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, patchTemperature, patchAlbedo, false, photometricAreaAverageOnly, 0.0, 0.0, 0.0, nullptr,
            nullptr, &patchMoltenPlateWeight));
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
    float outerMoltenPlateWeight = 0.0f;
    double outerBulkTemperatureKelvin = 0.0;
    if (patch.fluidKind == SurfaceFlowFluidKind::Magma && blendWeight < 1.0 &&
        static_cast<double>(blended.mobileDepthMeters) > magmaCrustMinimumDepthMeters) {
        outerBulkTemperatureKelvin =
            std::max(static_cast<double>(baseTemperatureKelvin), static_cast<double>(blended.bulkTemperatureKelvin));
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            patch, surfaceDirection, filterWidthMeters, outerBulkTemperatureKelvin,
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            outerBaseElevation, outerBaseTemperature, outerBaseAlbedo, true, photometricAreaAverageOnly, 0.0, 0.0, 0.0,
            &outerCrustActivityWeight, nullptr, &outerMoltenPlateWeight));
    }
    const bool isDrainedWaterPatch = patch.fluidKind == SurfaceFlowFluidKind::Water &&
                                     patch.mobileDepthMeters.size() >= stride * stride &&
                                     !(blended.mobileDepthMeters > 0.0f);
    const double effectivePatchElevationMeters =
        isDrainedWaterPatch ? std::min(patchElevation, outerBaseElevation) : patchElevation;
    outElevationMeters = outerBaseElevation + blendWeight * (effectivePatchElevationMeters - outerBaseElevation);
    outTemperatureKelvin =
        outerBaseTemperature + static_cast<float>(blendWeight) * (patchTemperature - outerBaseTemperature);
    outAlbedoRgb = outerBaseAlbedo + static_cast<float>(blendWeight) * (patchAlbedo - outerBaseAlbedo);
    const double clampedOuterCrustWeight = std::clamp(static_cast<double>(outerCrustActivityWeight), 0.0, 1.0);
    const double effectiveOverlayWeight = blendWeight + (1.0 - blendWeight) * clampedOuterCrustWeight;
    const auto assignOutput = [](auto* destination, auto value) noexcept {
        if (destination != nullptr) {
            *destination = value;
        }
    };
    assignOutput(flowOverlayBlendWeightOut, effectiveOverlayWeight);
    assignOutput(flowOverlayPatchAlbedoOut,
                 effectiveOverlayWeight > 1.0e-6
                     ? (outerBaseAlbedo +
                        static_cast<float>(blendWeight / effectiveOverlayWeight) * (patchAlbedo - outerBaseAlbedo))
                     : patchAlbedo);
    assignOutput(blendedMobileDepthMetersOut, blended.mobileDepthMeters);
    assignOutput(blendedWaveExposureFractionOut, blended.waveExposureFraction);
    assignOutput(blendedBreakingFoamFractionOut, blended.shallowWaterBreakingFoamFraction);
    assignOutput(blendedSurfaceVelocityEastMetersPerSecondOut,
                 resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(blendWeight,
                                                                           blended.surfaceVelocityEastMetersPerSecond));
    assignOutput(blendedSurfaceVelocitySouthMetersPerSecondOut,
                 resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                     blendWeight, blended.surfaceVelocitySouthMetersPerSecond));
    const float blendFloat = static_cast<float>(blendWeight);
    const float combinedMoltenWeight =
        blendFloat * patchMoltenPlateWeight + (1.0f - blendFloat) * outerMoltenPlateWeight;
    const float combinedMoltenBulkKelvin =
        combinedMoltenWeight > 1.0e-4f
            ? (blendFloat * patchMoltenPlateWeight * blended.bulkTemperatureKelvin +
               (1.0f - blendFloat) * outerMoltenPlateWeight * static_cast<float>(outerBulkTemperatureKelvin)) /
                  combinedMoltenWeight
            : 0.0f;
    assignOutput(blendedMoltenPlateWeightOut, combinedMoltenWeight);
    assignOutput(blendedMoltenBulkTemperatureKelvinOut, combinedMoltenBulkKelvin);
    const std::size_t expectedCells = stride * stride;
    const bool hasAuthoritativeMagmaLiquidFraction =
        patch.fluidKind == SurfaceFlowFluidKind::Magma && patch.liquidMassFraction.size() >= expectedCells;
    const float clampedMagmaLiquidFraction =
        (hasAuthoritativeMagmaLiquidFraction && std::isfinite(blended.liquidMassFraction))
            ? std::clamp(blended.liquidMassFraction, 0.0f, 1.0f)
            : 0.0f;
    assignOutput(blendedMagmaLiquidMassFractionOut, clampedMagmaLiquidFraction);
    assignOutput(hasAuthoritativeMagmaLiquidFractionOut, hasAuthoritativeMagmaLiquidFraction);
    assignOutput(patchOverlayBlendWeightOut, blendWeight);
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
