#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include "surface-relief/schema/ShorelineBlendCornerSample.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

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
    const auto interpolateScalarField = [&](const auto& field) noexcept -> double {
        return cornerWeights[0U] * static_cast<double>(field[southWestIndex]) +
               cornerWeights[1U] * static_cast<double>(field[southEastIndex]) +
               cornerWeights[2U] * static_cast<double>(field[northWestIndex]) +
               cornerWeights[3U] * static_cast<double>(field[northEastIndex]);
    };
    outPatchElevationMeters = interpolateScalarField(patch.surfaceElevationMeters);
    const std::size_t expectedCells =
        static_cast<std::size_t>(patch.gridSideCells) * static_cast<std::size_t>(patch.gridSideCells);
    const auto interpolateUnitField = [&](const std::vector<float>& field, float fallbackValue) noexcept -> float {
        return field.size() < expectedCells ? fallbackValue
                                            : static_cast<float>(std::clamp(interpolateScalarField(field), 0.0, 1.0));
    };
    const float blendedWaveExposureFraction = interpolateUnitField(patch.waveExposureFraction, 1.0f);
    const float blendedBreakingFoamFraction = interpolateUnitField(patch.breakingFoamFraction, 0.0f);
    const bool hasSurfaceVelocity = patch.surfaceVelocityEastMetersPerSecond.size() >= expectedCells &&
                                    patch.surfaceVelocitySouthMetersPerSecond.size() >= expectedCells;
    const bool isWaterFluid = patch.fluidKind == SurfaceFlowFluidKind::Water;
    const bool hasMobileDepth = patch.mobileDepthMeters.size() >= expectedCells;
    const bool hasAccretedThickness = !isWaterFluid && patch.accretedBedThicknessMeters.size() >= expectedCells;
    if (!hasMobileDepth && !hasAccretedThickness) {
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
            .liquidMassFraction = interpolateUnitField(patch.liquidMassFraction, 0.0f),
            .waveExposureFraction = blendedWaveExposureFraction,
            .shallowWaterBreakingFoamFraction = blendedBreakingFoamFraction,
            .surfaceVelocityEastMetersPerSecond =
                hasSurfaceVelocity
                    ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                          1.0, static_cast<float>(interpolateScalarField(patch.surfaceVelocityEastMetersPerSecond)))
                    : 0.0f,
            .surfaceVelocitySouthMetersPerSecond =
                hasSurfaceVelocity
                    ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                          1.0, static_cast<float>(interpolateScalarField(patch.surfaceVelocitySouthMetersPerSecond)))
                    : 0.0f,
            .matteAlbedoRgb = albedoSum,
        };
    }

    const bool hasBulkTemperature = patch.bulkTemperatureKelvin.size() >= expectedCells;
    const bool hasLiquidFraction = patch.liquidMassFraction.size() >= expectedCells;
    const bool hasInitialWaterMask = patch.initialWaterMask.size() >= expectedCells;
    double wetElevationSum = 0.0, wetWeightSum = 0.0;
    double initialWaterElevationSum = 0.0, initialWaterWeightSum = 0.0;
    bool allCornersWet = true;
    std::array<ShorelineBlendCornerSample, 4U> cornerSamples{};
    for (std::size_t corner = 0U; corner < 4U; ++corner) {
        const std::size_t cornerIndex = cornerIndices[corner];
        const double cornerWeight = cornerWeights[corner];
        const double cornerElevation = patch.surfaceElevationMeters[cornerIndex];
        const float mobileDepthMeters = (hasMobileDepth && std::isfinite(patch.mobileDepthMeters[cornerIndex]))
                                            ? std::max(0.0f, patch.mobileDepthMeters[cornerIndex])
                                            : 0.0f;
        const float accretedBedThicknessMeters =
            (hasAccretedThickness && std::isfinite(patch.accretedBedThicknessMeters[cornerIndex]))
                ? std::max(0.0f, patch.accretedBedThicknessMeters[cornerIndex])
                : 0.0f;
        const bool cornerIsWet =
            (mobileDepthMeters + accretedBedThicknessMeters) > localSurfaceFlowWettingThresholdMeters;
        const bool wasInitiallyWater = hasInitialWaterMask ? (patch.initialWaterMask[cornerIndex] != 0U) : true;
        if (cornerIsWet) {
            wetElevationSum += cornerWeight * cornerElevation;
            wetWeightSum += cornerWeight;
        }
        if (wasInitiallyWater) {
            initialWaterElevationSum += cornerWeight * cornerElevation;
            initialWaterWeightSum += cornerWeight;
        }
        allCornersWet = allCornersWet && cornerIsWet;
        cornerSamples[corner] = ShorelineBlendCornerSample{
            .temperatureKelvin = patch.temperatureKelvin[cornerIndex],
            .bulkTemperatureKelvin =
                hasBulkTemperature ? patch.bulkTemperatureKelvin[cornerIndex] : patch.temperatureKelvin[cornerIndex],
            .liquidMassFraction = hasLiquidFraction ? patch.liquidMassFraction[cornerIndex] : 1.0f,
            .mobileDepthMeters = mobileDepthMeters,
            .accretedBedThicknessMeters = accretedBedThicknessMeters,
            .surfaceVelocityEastMetersPerSecond =
                hasSurfaceVelocity ? patch.surfaceVelocityEastMetersPerSecond[cornerIndex] : 0.0f,
            .surfaceVelocitySouthMetersPerSecond =
                hasSurfaceVelocity ? patch.surfaceVelocitySouthMetersPerSecond[cornerIndex] : 0.0f,
            .matteAlbedoRgb = patch.matteAlbedoRgb[cornerIndex],
            .bilinearWeight = cornerWeight,
            .wasInitiallyWater = wasInitiallyWater,
        };
    }
    if (isWaterFluid && !allCornersWet) {
        if (wetWeightSum > 1.0e-9) {
            outPatchElevationMeters = wetElevationSum / wetWeightSum;
        } else if (initialWaterWeightSum > 1.0e-9) {
            outPatchElevationMeters = initialWaterElevationSum / initialWaterWeightSum;
        }
    }
    BlendedShorelineOverlayAttributes result = blendFourCornerShorelineOverlayAttributes(cornerSamples, isWaterFluid);
    result.waveExposureFraction = blendedWaveExposureFraction;
    result.shallowWaterBreakingFoamFraction = blendedBreakingFoamFraction;
    return result;
}

} // namespace derivean::engine::surfaceExplorer
