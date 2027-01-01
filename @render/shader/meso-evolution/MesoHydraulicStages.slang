// Multi-scale stage transitions (Mode 0 downsample 2048 -> 512, Mode 2 bicubic delta upsample 512 -> 2048) and
// shared 8-neighbor stencil tables for MesoHydraulicAndThermal.comp.slang. Strictly <= 250 lines.
#pragma once

#include "meso-evolution/MesoHydraulicPhysics.slang"

static const int2 hydraulicNeighborOffsets[8] = {
    int2(-1, -1), int2(0, -1), int2(1, -1), int2(-1, 0),
    int2(1, 0),   int2(-1, 1), int2(0, 1),  int2(1, 1),
};
static const float hydraulicNeighborDistanceFactors[8] = {
    1.41421356, 1.0, 1.41421356, 1.0, 1.0, 1.41421356, 1.0, 1.41421356,
};
static const float hydraulicContourWidthWeights[8] = {
    0.35355339, 0.5, 0.35355339, 0.5, 0.5, 0.35355339, 0.5, 0.35355339,
};

void executeMesoHydraulicDownsample(Sampler2D sourceElevationTexture, Sampler2D sourceSeedMasksTexture,
                                    Sampler2D sourceSurfaceMaterialTexture,
                                    WTexture2D<float> destinationElevationTexture,
                                    WTexture2D<float4> destinationFlowTexture,
                                    WTexture2D<float4> destinationSeedMasksTexture,
                                    WTexture2D<float4> destinationSurfaceMaterialTexture, uint2 pixelCoordinate,
                                    uint gridDimension, uint preserveMode, float channelBaseLevelMeters) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const int2 baseFineTexel = int2(pixelCoordinate) * 4;
    float elevationSum = 0.0;
    float4 maskSum = float4(0.0, 0.0, 0.0, 0.0);
    float4 materialSum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (int offsetY = 0; offsetY < 4; ++offsetY) {
        [unroll]
        for (int offsetX = 0; offsetX < 4; ++offsetX) {
            const int2 probe = baseFineTexel + int2(offsetX, offsetY);
            elevationSum += sampleGridTexelNearest(sourceElevationTexture, probe, mesoEvolutionFineDimension).x;
            maskSum += sampleGridTexelNearest(sourceSeedMasksTexture, probe, mesoEvolutionFineDimension);
            if (preserveMode == mesoHydraulicModeGeneralRecipe) {
                materialSum += sampleGridTexelNearest(sourceSurfaceMaterialTexture, probe, mesoEvolutionFineDimension);
            }
        }
    }
    const float averageElevation = elevationSum * (1.0 / 16.0);
    const float waterLowEdge = (preserveMode == mesoHydraulicModeGeneralRecipe && channelBaseLevelMeters > 1.0)
                                   ? (channelBaseLevelMeters - 2.0)
                                   : 54.0;
    const float initialWater = 0.06 * smoothstep(waterLowEdge, waterLowEdge + 86.0, averageElevation);
    destinationElevationTexture.Store(pixelCoordinate, averageElevation);
    destinationFlowTexture.Store(pixelCoordinate, float4(initialWater, 0.0, 0.0, 0.0));
    destinationSeedMasksTexture.Store(pixelCoordinate, maskSum * (1.0 / 16.0));
    destinationSurfaceMaterialTexture.Store(
        pixelCoordinate,
        (preserveMode == mesoHydraulicModeGeneralRecipe) ? (materialSum * (1.0 / 16.0)) : float4(0.5, 0.0, 0.0, 0.0));
}

void executeMesoHydraulicUpsample(Sampler2D coarseElevationTexture, Sampler2D coarseFlowTexture,
                                  Sampler2D baselineCoarseElevationTexture, Sampler2D fineBaseElevationTexture,
                                  Sampler2D fineBaseMaterialTexture, WTexture2D<float> destinationElevationTexture,
                                  WTexture2D<float4> destinationFlowTexture,
                                  WTexture2D<float4> destinationMaterialTexture, uint2 pixelCoordinate,
                                  uint gridDimension, uint preserveMode, float domainSpanMeters) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const float inverseSpan = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 normalizedCoordinates = float2(pixelCoordinate) * inverseSpan;
    const int2 fineTexel = int2(pixelCoordinate);
    const float originalElevationMeters =
        sampleGridTexelNearest(fineBaseElevationTexture, fineTexel, gridDimension).x;
    const float coarseDeltaMeters = sampleCoarseElevationDeltaCubic(
        coarseElevationTexture, baselineCoarseElevationTexture, normalizedCoordinates);
    const float4 coarseFlowState =
        sampleGridBilinear(coarseFlowTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
    const float boundaryGuard =
        1.0 - smoothstep(0.475, 0.498, max(abs(normalizedCoordinates.x - 0.5), abs(normalizedCoordinates.y - 0.5)));

    float regimeUpsampleGate = 1.0;
    if (preserveMode == mesoHydraulicModeSteppedBlock || preserveMode == mesoHydraulicModeConcentricRimCone) {
        const float eastMeters =
            sampleGridTexelNearest(fineBaseElevationTexture, fineTexel + int2(1, 0), gridDimension).x;
        const float westMeters =
            sampleGridTexelNearest(fineBaseElevationTexture, fineTexel + int2(-1, 0), gridDimension).x;
        const float southMeters =
            sampleGridTexelNearest(fineBaseElevationTexture, fineTexel + int2(0, 1), gridDimension).x;
        const float northMeters =
            sampleGridTexelNearest(fineBaseElevationTexture, fineTexel + int2(0, -1), gridDimension).x;
        const float fineSlope =
            length(float2(eastMeters - westMeters, southMeters - northMeters)) / max(2.0 * domainSpanMeters * inverseSpan, 1.0);
        const float fineConvexityMeters =
            originalElevationMeters - 0.25 * (eastMeters + westMeters + southMeters + northMeters);
        if (preserveMode == mesoHydraulicModeSteppedBlock) {
            regimeUpsampleGate = smoothstep(0.26, 0.42, fineSlope) * (1.0 - smoothstep(0.68, 0.94, fineSlope)) *
                                 (1.0 - smoothstep(0.05, 0.26, fineConvexityMeters)) *
                                 smoothstep(56.0, 125.0, originalElevationMeters);
        } else {
            regimeUpsampleGate =
                (1.0 - smoothstep(0.08, 0.34, fineConvexityMeters)) * (1.0 - smoothstep(0.82, 1.24, fineSlope));
        }
    }

    const float preservedWaterScale = (preserveMode == mesoHydraulicModeSteppedBlock) ? 0.25 : 0.58;
    destinationElevationTexture.Store(
        pixelCoordinate, max(originalElevationMeters + coarseDeltaMeters * boundaryGuard * regimeUpsampleGate, 8.0));
    destinationFlowTexture.Store(
        pixelCoordinate,
        float4(coarseFlowState.x * preservedWaterScale, coarseFlowState.y * 0.22 * regimeUpsampleGate,
               coarseFlowState.z * regimeUpsampleGate, coarseFlowState.w * regimeUpsampleGate));
    const float4 fineBaseMaterial =
        (preserveMode == mesoHydraulicModeGeneralRecipe)
            ? sampleGridTexelNearest(fineBaseMaterialTexture, fineTexel, gridDimension)
            : float4(0.5, 0.0, 0.0, 0.0);
    destinationMaterialTexture.Store(
        pixelCoordinate,
        float4(fineBaseMaterial.x, fineBaseMaterial.y,
               min(fineBaseMaterial.z + coarseFlowState.w * 0.65 * boundaryGuard, 128.0), fineBaseMaterial.w));
}
