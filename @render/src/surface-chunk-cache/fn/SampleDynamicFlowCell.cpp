#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

using namespace engine::surfaceExplorer;

float PackedAlbedoCache::pack(glm::vec3 albedo) noexcept {
    if (albedo == lastAlbedo) {
        return lastPacked;
    }
    lastAlbedo = albedo;
    lastPacked = packSurfaceMatteAlbedoToSafeFloat(albedo);
    return lastPacked;
}

DynamicFlowCellTemplate buildDynamicFlowCellTemplate(const LocalSurfaceFlowSnapshot& localFlow,
                                                     glm::dvec3 surfaceDirection, double baseElevationMeters,
                                                     float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb,
                                                     bool& hasAnyBlendedCell) noexcept {
    DynamicFlowCellTemplate result{
        .southWestIndex = invalidLocalFlowCellIndex,
        .weightEast = 0.0f,
        .weightSouth = 0.0f,
        .blendWeight = 0.0f,
        .baseElevationMeters = baseElevationMeters,
        .baseTemperatureKelvin = baseTemperatureKelvin,
        .baseMatteAlbedoRgb = baseMatteAlbedoRgb,
    };

    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(localFlow, surfaceDirection, localMeters)) {
        return result;
    }
    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= localFlow.halfExtentMeters) {
        return result;
    }

    const double side = static_cast<double>(localFlow.gridSideCells);
    const double continuousEast = std::clamp(
        (localMeters.x + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth = std::clamp(
        (localMeters.y + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t maximumBaseIndex = static_cast<std::size_t>(localFlow.gridSideCells - 2U);
    const std::size_t firstColumnIndex = std::min(static_cast<std::size_t>(continuousEast), maximumBaseIndex);
    const std::size_t firstRowIndex = std::min(static_cast<std::size_t>(continuousSouth), maximumBaseIndex);

    const double radialClearance = localFlow.halfExtentMeters - radialDistance;
    double blendWeight = 1.0;
    if (localFlow.edgeBlendMarginMeters > 0.0 && radialClearance < localFlow.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / localFlow.edgeBlendMarginMeters, 0.0, 1.0);
        blendWeight = normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }

    result.southWestIndex = static_cast<std::uint32_t>(firstRowIndex * localFlow.gridSideCells + firstColumnIndex);
    result.weightEast = static_cast<float>(continuousEast - static_cast<double>(firstColumnIndex));
    result.weightSouth = static_cast<float>(continuousSouth - static_cast<double>(firstRowIndex));
    result.blendWeight = static_cast<float>(blendWeight);
    hasAnyBlendedCell = true;
    return result;
}

SampledSurfaceCell evaluateDynamicFlowCell(const LocalSurfaceFlowSnapshot& localFlow,
                                           const DynamicFlowCellTemplate& cellTemplate,
                                           const SampledSurfaceCell& baseCell,
                                           PackedAlbedoCache& albedoCache) noexcept {
    if (cellTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        SampledSurfaceCell ambientCell = baseCell;
        ambientCell.surfaceTemperatureKelvin =
            evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, baseCell.surfaceTemperatureKelvin);
        return ambientCell;
    }
    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = cellTemplate.southWestIndex;
    const std::size_t southEastIndex = southWestIndex + 1U;
    const std::size_t northWestIndex = southWestIndex + stride;
    const std::size_t northEastIndex = northWestIndex + 1U;

    const double weightEast = static_cast<double>(cellTemplate.weightEast);
    const double weightSouth = static_cast<double>(cellTemplate.weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightSouthEast = weightEast * (1.0 - weightSouth);
    const double weightNorthWest = (1.0 - weightEast) * weightSouth;
    const double weightNorthEast = weightEast * weightSouth;

    const double patchElevation = weightSouthWest * localFlow.surfaceElevationMeters[southWestIndex] +
                                  weightSouthEast * localFlow.surfaceElevationMeters[southEastIndex] +
                                  weightNorthWest * localFlow.surfaceElevationMeters[northWestIndex] +
                                  weightNorthEast * localFlow.surfaceElevationMeters[northEastIndex];

    const bool hasMobileDepth = localFlow.mobileDepthMeters.size() >= stride * stride;
    bool useMixedShorelinePath = false;
    bool wetSouthWest = false;
    bool wetSouthEast = false;
    bool wetNorthWest = false;
    bool wetNorthEast = false;
    float depthSouthWest = 0.0f;
    float depthSouthEast = 0.0f;
    float depthNorthWest = 0.0f;
    float depthNorthEast = 0.0f;
    if (hasMobileDepth) {
        constexpr float wettingThresholdMeters = 1.0e-3f;
        depthSouthWest = localFlow.mobileDepthMeters[southWestIndex];
        depthSouthEast = localFlow.mobileDepthMeters[southEastIndex];
        depthNorthWest = localFlow.mobileDepthMeters[northWestIndex];
        depthNorthEast = localFlow.mobileDepthMeters[northEastIndex];
        wetSouthWest = depthSouthWest > wettingThresholdMeters;
        wetSouthEast = depthSouthEast > wettingThresholdMeters;
        wetNorthWest = depthNorthWest > wettingThresholdMeters;
        wetNorthEast = depthNorthEast > wettingThresholdMeters;
        const bool allWet = wetSouthWest && wetSouthEast && wetNorthWest && wetNorthEast;
        const bool allDry = !wetSouthWest && !wetSouthEast && !wetNorthWest && !wetNorthEast;
        useMixedShorelinePath = !allWet && !allDry;
    }

    float patchTemperature = 0.0f;
    glm::vec3 patchAlbedo{0.0f, 0.0f, 0.0f};
    if (!useMixedShorelinePath) {
        patchTemperature =
            static_cast<float>(weightSouthWest * static_cast<double>(localFlow.temperatureKelvin[southWestIndex]) +
                               weightSouthEast * static_cast<double>(localFlow.temperatureKelvin[southEastIndex]) +
                               weightNorthWest * static_cast<double>(localFlow.temperatureKelvin[northWestIndex]) +
                               weightNorthEast * static_cast<double>(localFlow.temperatureKelvin[northEastIndex]));
        patchAlbedo = static_cast<float>(weightSouthWest) * localFlow.matteAlbedoRgb[southWestIndex] +
                      static_cast<float>(weightSouthEast) * localFlow.matteAlbedoRgb[southEastIndex] +
                      static_cast<float>(weightNorthWest) * localFlow.matteAlbedoRgb[northWestIndex] +
                      static_cast<float>(weightNorthEast) * localFlow.matteAlbedoRgb[northEastIndex];
    } else {
        double wetWeightSum = 0.0;
        double wetTemperatureSum = 0.0;
        glm::vec3 wetAlbedoSum{0.0f, 0.0f, 0.0f};
        double dryWeightSum = 0.0;
        double dryTemperatureSum = 0.0;
        glm::vec3 dryAlbedoSum{0.0f, 0.0f, 0.0f};
        const auto accumulateCorner = [&](std::size_t cornerIndex, double cornerWeight, bool isWet) noexcept {
            const double cornerTemperature = static_cast<double>(localFlow.temperatureKelvin[cornerIndex]);
            const glm::vec3& cornerAlbedo = localFlow.matteAlbedoRgb[cornerIndex];
            if (isWet) {
                wetWeightSum += cornerWeight;
                wetTemperatureSum += cornerWeight * cornerTemperature;
                wetAlbedoSum += static_cast<float>(cornerWeight) * cornerAlbedo;
            } else {
                dryWeightSum += cornerWeight;
                dryTemperatureSum += cornerWeight * cornerTemperature;
                dryAlbedoSum += static_cast<float>(cornerWeight) * cornerAlbedo;
            }
        };
        accumulateCorner(southWestIndex, weightSouthWest, wetSouthWest);
        accumulateCorner(southEastIndex, weightSouthEast, wetSouthEast);
        accumulateCorner(northWestIndex, weightNorthWest, wetNorthWest);
        accumulateCorner(northEastIndex, weightNorthEast, wetNorthEast);

        const auto smoothstepUnit = [](float value, float edgeStart, float edgeEnd) noexcept -> float {
            const float fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0f, 1.0f);
            return fraction * fraction * (3.0f - 2.0f * fraction);
        };
        const float subCellDepthMeters = static_cast<float>(weightSouthWest * static_cast<double>(depthSouthWest) +
                                                            weightSouthEast * static_cast<double>(depthSouthEast) +
                                                            weightNorthWest * static_cast<double>(depthNorthWest) +
                                                            weightNorthEast * static_cast<double>(depthNorthEast));
        const float wetFractionFloat = static_cast<float>(wetWeightSum);
        const float occupancyBlend = smoothstepUnit(wetFractionFloat, 0.42f, 0.62f);
        const float depthGate = smoothstepUnit(subCellDepthMeters, 0.005f, 0.06f);
        const float wetEdgeContinuity = smoothstepUnit(wetFractionFloat, 0.85f, 1.0f);
        const float shorelineBlend = occupancyBlend * std::max(depthGate, wetEdgeContinuity);

        const float dryTemperature = dryWeightSum > 1.0e-9
                                         ? static_cast<float>(dryTemperatureSum / dryWeightSum)
                                         : static_cast<float>(wetTemperatureSum / std::max(wetWeightSum, 1.0e-9));
        const float wetTemperature =
            wetWeightSum > 1.0e-9 ? static_cast<float>(wetTemperatureSum / wetWeightSum) : dryTemperature;
        const glm::vec3 dryAlbedo = dryWeightSum > 1.0e-9
                                        ? (dryAlbedoSum / static_cast<float>(dryWeightSum))
                                        : (wetAlbedoSum / static_cast<float>(std::max(wetWeightSum, 1.0e-9)));
        const glm::vec3 wetAlbedo =
            wetWeightSum > 1.0e-9 ? (wetAlbedoSum / static_cast<float>(wetWeightSum)) : dryAlbedo;
        patchTemperature = dryTemperature + shorelineBlend * (wetTemperature - dryTemperature);
        patchAlbedo = dryAlbedo + shorelineBlend * (wetAlbedo - dryAlbedo);
    }

    const float blendFloat = cellTemplate.blendWeight;
    double finalElevation = patchElevation;
    float finalTemperature = patchTemperature;
    glm::vec3 finalAlbedo = patchAlbedo;
    if (blendFloat < 1.0f) {
        const double blendDouble = static_cast<double>(blendFloat);
        const float ambientBaseTemperature =
            evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, cellTemplate.baseTemperatureKelvin);
        finalElevation =
            cellTemplate.baseElevationMeters + blendDouble * (patchElevation - cellTemplate.baseElevationMeters);
        finalTemperature = ambientBaseTemperature + blendFloat * (patchTemperature - ambientBaseTemperature);
        finalAlbedo = cellTemplate.baseMatteAlbedoRgb + blendFloat * (patchAlbedo - cellTemplate.baseMatteAlbedoRgb);
    }
    return SampledSurfaceCell{
        .column = makeSurfaceVoxelColumn(finalElevation),
        .surfaceTemperatureKelvin = finalTemperature,
        .matteAlbedoRgb = finalAlbedo,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedo),
    };
}

float evaluateDynamicFlowCornerElevationMeters(const LocalSurfaceFlowSnapshot& localFlow,
                                               const DynamicFlowCellTemplate& cornerTemplate) noexcept {
    if (cornerTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        return static_cast<float>(cornerTemplate.baseElevationMeters);
    }
    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = cornerTemplate.southWestIndex;
    const std::size_t southEastIndex = southWestIndex + 1U;
    const std::size_t northWestIndex = southWestIndex + stride;
    const std::size_t northEastIndex = northWestIndex + 1U;
    const double weightEast = static_cast<double>(cornerTemplate.weightEast);
    const double weightSouth = static_cast<double>(cornerTemplate.weightSouth);
    const double patchElevation =
        (1.0 - weightEast) * (1.0 - weightSouth) * localFlow.surfaceElevationMeters[southWestIndex] +
        weightEast * (1.0 - weightSouth) * localFlow.surfaceElevationMeters[southEastIndex] +
        (1.0 - weightEast) * weightSouth * localFlow.surfaceElevationMeters[northWestIndex] +
        weightEast * weightSouth * localFlow.surfaceElevationMeters[northEastIndex];
    const double blendDouble = static_cast<double>(cornerTemplate.blendWeight);
    const double finalElevation =
        cornerTemplate.baseElevationMeters + blendDouble * (patchElevation - cornerTemplate.baseElevationMeters);
    return static_cast<float>(finalElevation);
}

} // namespace derivean::render::world
