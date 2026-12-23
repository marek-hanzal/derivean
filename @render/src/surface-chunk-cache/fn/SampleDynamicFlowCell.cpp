#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

[[nodiscard]] double resolveTemplateOuterBulkTemperatureKelvin(const DynamicFlowCellTemplate& cellTemplate,
                                                               float fallbackTemperatureKelvin) noexcept {
    return cellTemplate.baseMoltenBulkTemperatureKelvin > 0.0f
               ? static_cast<double>(cellTemplate.baseMoltenBulkTemperatureKelvin)
               : static_cast<double>(fallbackTemperatureKelvin);
}

} // namespace

void projectDynamicFlowCellTemplateOntoLocalFlow(const LocalSurfaceFlowSnapshot& localFlow,
                                                 DynamicFlowCellTemplate& templateInOut,
                                                 bool& hasAnyBlendedCell) noexcept {
    templateInOut.southWestIndex = invalidLocalFlowCellIndex;
    templateInOut.weightEast = 0.0f;
    templateInOut.weightSouth = 0.0f;
    templateInOut.blendWeight = 0.0f;

    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(localFlow, templateInOut.surfaceDirectionUnit, localMeters)) {
        return;
    }
    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= localFlow.halfExtentMeters) {
        return;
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

    templateInOut.southWestIndex =
        static_cast<std::uint32_t>(firstRowIndex * localFlow.gridSideCells + firstColumnIndex);
    templateInOut.weightEast = static_cast<float>(continuousEast - static_cast<double>(firstColumnIndex));
    templateInOut.weightSouth = static_cast<float>(continuousSouth - static_cast<double>(firstRowIndex));
    templateInOut.blendWeight = static_cast<float>(blendWeight);
    hasAnyBlendedCell = true;
}

DynamicFlowCellTemplate buildDynamicFlowCellTemplate(const LocalSurfaceFlowSnapshot& localFlow,
                                                     glm::dvec3 surfaceDirection, double baseElevationMeters,
                                                     float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb,
                                                     bool& hasAnyBlendedCell) noexcept {
    DynamicFlowCellTemplate result{
        .baseElevationMeters = baseElevationMeters,
        .baseTemperatureKelvin = baseTemperatureKelvin,
        .baseMoltenBulkTemperatureKelvin = baseTemperatureKelvin,
        .baseMatteAlbedoRgb = baseMatteAlbedoRgb,
        .surfaceDirectionUnit = surfaceDirection,
    };
    projectDynamicFlowCellTemplateOntoLocalFlow(localFlow, result, hasAnyBlendedCell);
    return result;
}

SampledSurfaceCell evaluateDynamicFlowCell(const LocalSurfaceFlowSnapshot& localFlow,
                                           const DynamicFlowCellTemplate& cellTemplate,
                                           const SampledSurfaceCell& baseCell, PackedAlbedoCache& albedoCache,
                                           double* continuousElevationMetersOut) noexcept {
    if (cellTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        SampledSurfaceCell outerCell = baseCell;
        double outerElevation = cellTemplate.baseElevationMeters;
        const double outerBulkTemperatureKelvin =
            resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerCell.surfaceTemperatureKelvin);
        if (applyMagmaOceanCrustToFlowOverlay(localFlow, cellTemplate.surfaceDirectionUnit, 0.25,
                                              outerBulkTemperatureKelvin, 1.0, 1.0, outerElevation,
                                              outerCell.surfaceTemperatureKelvin, outerCell.matteAlbedoRgb, true)) {
            outerCell.column = makeSurfaceVoxelColumn(outerElevation);
            outerCell.packedMatteAlbedo = albedoCache.pack(outerCell.matteAlbedoRgb);
            outerCell.stratigraphy = StratigraphicWallProfile{};
        } else if (localFlow.useUniformAmbientShaderCooling) {
            outerCell.surfaceTemperatureKelvin =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, baseCell.surfaceTemperatureKelvin);
        }
        if (continuousElevationMetersOut != nullptr) {
            *continuousElevationMetersOut = outerElevation;
        }
        return outerCell;
    }

    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = cellTemplate.southWestIndex;
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended = sampleLocalFlowGridAttributes(
        localFlow, southWestIndex, southWestIndex + 1U, southWestIndex + stride, southWestIndex + stride + 1U,
        static_cast<double>(cellTemplate.weightEast), static_cast<double>(cellTemplate.weightSouth), patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;

    const bool isMagmaPatch = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    if (isMagmaPatch) {
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            localFlow, cellTemplate.surfaceDirectionUnit, 0.25, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, patchTemperature, patchAlbedo, false));
    }

    const double effectiveBlendDouble =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cellTemplate.blendWeight));
    if (!(effectiveBlendDouble > 0.0)) {
        if (continuousElevationMetersOut != nullptr) {
            *continuousElevationMetersOut = cellTemplate.baseElevationMeters;
        }
        SampledSurfaceCell dryCell = baseCell;
        if (dryCell.packedMatteAlbedo == 0.0f) {
            dryCell.packedMatteAlbedo =
                albedoCache.pack(dryCell.matteAlbedoRgb,
                                 computeOceanDecompositionLiquidWaterFraction(cellTemplate.oceanSurfaceDecomposition));
        }
        return dryCell;
    }
    const bool hasFloatingSeaIce = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                   hasFloatingSeaIceDecomposition(cellTemplate.oceanSurfaceDecomposition);
    const float blendFloat = static_cast<float>(effectiveBlendDouble);
    double finalElevation = patchElevation;
    float finalTemperature = patchTemperature;
    glm::vec3 finalAlbedo = patchAlbedo;
    if (blendFloat < 1.0f) {
        const double blendDouble = effectiveBlendDouble;
        double outerBaseElevation =
            hasFloatingSeaIce
                ? (cellTemplate.baseElevationMeters - cellTemplate.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters)
                : cellTemplate.baseElevationMeters;
        float outerBaseTemperature = cellTemplate.baseTemperatureKelvin;
        glm::vec3 outerBaseAlbedo =
            hasFloatingSeaIce ? evaluatePopeFryWaterAlbedoRgb(
                                    cellTemplate.oceanSurfaceDecomposition.dryBedAlbedoRgb,
                                    cellTemplate.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                                    static_cast<double>(cellTemplate.oceanSurfaceDecomposition.seabedWetnessFraction))
                              : cellTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerBaseTemperature);
        if ((!isMagmaPatch || !applyMagmaOceanCrustToFlowOverlay(
                                  localFlow, cellTemplate.surfaceDirectionUnit, 0.25, outerBulkTemperatureKelvin, 1.0,
                                  1.0, outerBaseElevation, outerBaseTemperature, outerBaseAlbedo, true)) &&
            localFlow.useUniformAmbientShaderCooling) {
            outerBaseTemperature =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, cellTemplate.baseTemperatureKelvin);
        }
        finalElevation = outerBaseElevation + blendDouble * (patchElevation - outerBaseElevation);
        finalTemperature = outerBaseTemperature + blendFloat * (patchTemperature - outerBaseTemperature);
        finalAlbedo = outerBaseAlbedo + blendFloat * (patchAlbedo - outerBaseAlbedo);
    }
    float breakingFoamFraction = 0.0f, effectiveSeaIceBlend = 0.0f;
    applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
        localFlow, cellTemplate.oceanSurfaceDecomposition, cellTemplate.surfaceDirectionUnit, effectiveBlendDouble,
        hasFloatingSeaIce, finalElevation, &finalAlbedo, nullptr, &breakingFoamFraction, &effectiveSeaIceBlend);
    if (continuousElevationMetersOut != nullptr) {
        *continuousElevationMetersOut = finalElevation;
    }
    const float liquidWaterFraction =
        resolveDynamicWaterCellLiquidFraction(localFlow, cellTemplate.oceanSurfaceDecomposition, effectiveBlendDouble,
                                              blended.mobileDepthMeters, effectiveSeaIceBlend, breakingFoamFraction);
    return SampledSurfaceCell{
        .column = makeSurfaceVoxelColumn(finalElevation),
        .surfaceTemperatureKelvin = finalTemperature,
        .matteAlbedoRgb = finalAlbedo,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedo, liquidWaterFraction),
    };
}

float evaluateDynamicFlowCornerElevationMeters(const LocalSurfaceFlowSnapshot& localFlow,
                                               const DynamicFlowCellTemplate& cornerTemplate) noexcept {
    if (cornerTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        double outerElevation = cornerTemplate.baseElevationMeters;
        float outerTemperature = cornerTemplate.baseTemperatureKelvin;
        glm::vec3 outerAlbedo = cornerTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, outerTemperature);
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(localFlow, cornerTemplate.surfaceDirectionUnit, 0.25,
                                                            outerBulkTemperatureKelvin, 1.0, 1.0, outerElevation,
                                                            outerTemperature, outerAlbedo, true));
        return static_cast<float>(outerElevation);
    }

    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = cornerTemplate.southWestIndex;
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        sampleLocalFlowGridAttributes(localFlow, southWestIndex, southWestIndex + 1U, southWestIndex + stride,
                                      southWestIndex + stride + 1U, static_cast<double>(cornerTemplate.weightEast),
                                      static_cast<double>(cornerTemplate.weightSouth), patchElevation);
    const bool isMagmaPatch = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    if (isMagmaPatch) {
        float unusedTemperature = blended.temperatureKelvin;
        glm::vec3 unusedAlbedo = blended.matteAlbedoRgb;
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            localFlow, cornerTemplate.surfaceDirectionUnit, 0.25, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, unusedTemperature, unusedAlbedo, false));
    }

    const double blendDouble =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cornerTemplate.blendWeight));
    if (!(blendDouble > 0.0)) {
        return static_cast<float>(cornerTemplate.baseElevationMeters);
    }
    const bool hasFloatingSeaIce = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                   hasFloatingSeaIceDecomposition(cornerTemplate.oceanSurfaceDecomposition);
    double outerBaseElevation =
        hasFloatingSeaIce
            ? (cornerTemplate.baseElevationMeters - cornerTemplate.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters)
            : cornerTemplate.baseElevationMeters;
    if (isMagmaPatch && blendDouble < 1.0) {
        float outerTemperature = cornerTemplate.baseTemperatureKelvin;
        glm::vec3 outerAlbedo = cornerTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, outerTemperature);
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(localFlow, cornerTemplate.surfaceDirectionUnit, 0.25,
                                                            outerBulkTemperatureKelvin, 1.0, 1.0, outerBaseElevation,
                                                            outerTemperature, outerAlbedo, true));
    }
    double finalElevation = outerBaseElevation + blendDouble * (patchElevation - outerBaseElevation);
    applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(localFlow, cornerTemplate.oceanSurfaceDecomposition,
                                                        cornerTemplate.surfaceDirectionUnit, blendDouble,
                                                        hasFloatingSeaIce, finalElevation, nullptr);
    return static_cast<float>(finalElevation);
}

} // namespace derivean::render::world
