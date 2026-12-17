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
    float patchTemperature = 0.0f;
    glm::vec3 patchAlbedo{0.0f, 0.0f, 0.0f};
    if (!hasMobileDepth) {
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
        const auto makeCornerSample = [&](std::size_t cornerIndex, double cornerWeight) noexcept {
            return ShorelineBlendCornerSample{
                .temperatureKelvin = localFlow.temperatureKelvin[cornerIndex],
                .liquidMassFraction = 0.0f,
                .mobileDepthMeters = localFlow.mobileDepthMeters[cornerIndex],
                .matteAlbedoRgb = localFlow.matteAlbedoRgb[cornerIndex],
                .bilinearWeight = cornerWeight,
            };
        };
        const BlendedShorelineOverlayAttributes blended = blendFourCornerShorelineOverlayAttributes({{
            makeCornerSample(southWestIndex, weightSouthWest),
            makeCornerSample(southEastIndex, weightSouthEast),
            makeCornerSample(northWestIndex, weightNorthWest),
            makeCornerSample(northEastIndex, weightNorthEast),
        }});
        patchTemperature = blended.temperatureKelvin;
        patchAlbedo = blended.matteAlbedoRgb;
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
