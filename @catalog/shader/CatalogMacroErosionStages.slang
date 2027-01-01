// Stage transition helpers (Mode 0 downsample, Mode 2 bicubic delta upsample, Mode 3 eroded mask finalization) for
// CatalogMacroErodeHeightfield.comp.slang. Keeps each Slang unit strictly <= 250 lines with one clear responsibility.
#pragma once

#include "CatalogMacroErosionCommon.slang"

void executeErosionDownsamplePass(Sampler2D sourceElevationTexture, Sampler2D sourceMasksTexture,
                                  WTexture2D<float> destinationElevationTexture,
                                  WTexture2D<float4> destinationFlowTexture, WTexture2D<float4> destinationMasksTexture,
                                  uint2 pixelCoordinate, uint gridDimension) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const int2 baseHighTexel = int2(pixelCoordinate) * 4;
    float elevationSum = 0.0;
    float4 maskSum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (int offsetY = 0; offsetY < 4; ++offsetY) {
        [unroll]
        for (int offsetX = 0; offsetX < 4; ++offsetX) {
            const int2 probe = baseHighTexel + int2(offsetX, offsetY);
            elevationSum += sampleErosionTexelNearest(sourceElevationTexture, probe, catalogMacroHeightfieldDimension).x;
            maskSum += sampleErosionTexelNearest(sourceMasksTexture, probe, catalogMacroHeightfieldDimension);
        }
    }
    const float averageElevation = elevationSum * (1.0 / 16.0);
    const float initialWater = 0.06 * smoothstep(54.0, 140.0, averageElevation);
    destinationElevationTexture.Store(pixelCoordinate, averageElevation);
    destinationFlowTexture.Store(pixelCoordinate, float4(initialWater, 0.0, 0.0, 0.0));
    destinationMasksTexture.Store(pixelCoordinate, maskSum * (1.0 / 16.0));
}

void executeErosionUpsamplePass(Sampler2D sourceElevationTexture, Sampler2D sourceFlowTexture,
                                Sampler2D referenceElevationTexture, Sampler2D highBaseElevationTexture,
                                WTexture2D<float> destinationElevationTexture,
                                WTexture2D<float4> destinationFlowTexture, uint2 pixelCoordinate, uint gridDimension,
                                uint reliefRegimeIndex) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const float inverseSpan = 1.0 / float(gridDimension - 1u);
    const float2 normalizedCoordinates = float2(pixelCoordinate) * inverseSpan;
    const float originalElevationMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, int2(pixelCoordinate), gridDimension).x;
    const float coarseDeltaMeters =
        sampleCoarseElevationDeltaCubic(sourceElevationTexture, referenceElevationTexture, normalizedCoordinates);
    const float4 coarseFlowState = sampleCoarseFlowBilinear(sourceFlowTexture, normalizedCoordinates);
    const float boundaryGuard =
        1.0 - smoothstep(0.475, 0.498, max(abs(normalizedCoordinates.x - 0.5), abs(normalizedCoordinates.y - 0.5)));
    const float preservedWaterScale = (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) ? 0.35 : 0.58;
    destinationElevationTexture.Store(pixelCoordinate,
                                      max(originalElevationMeters + coarseDeltaMeters * boundaryGuard, 8.0));
    destinationFlowTexture.Store(
        pixelCoordinate,
        float4(coarseFlowState.x * preservedWaterScale, coarseFlowState.y * 0.22, coarseFlowState.z,
               coarseFlowState.w));
}

void executeErosionFinalizeMasksPass(Sampler2D sourceFlowTexture, Sampler2D sourceMasksTexture,
                                     WTexture2D<float4> destinationMasksTexture, uint2 pixelCoordinate,
                                     uint gridDimension) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const int2 texelCoordinate = int2(pixelCoordinate);
    const float4 originalMasks = sampleErosionTexelNearest(sourceMasksTexture, texelCoordinate, gridDimension);
    const float4 flowState = sampleErosionTexelNearest(sourceFlowTexture, texelCoordinate, gridDimension);
    const float erosionBoost = saturate(flowState.z / 36.0);
    const float depositionBlanket = saturate(flowState.w / 22.0);
    const float updatedRockExposure = saturate(originalMasks.x + erosionBoost * 0.38 - depositionBlanket * 0.44);
    const float updatedSharpness = saturate(originalMasks.y + erosionBoost * 0.30 - depositionBlanket * 0.26);
    const float updatedIncision = saturate(max(originalMasks.z, erosionBoost * 0.85) * (1.0 - depositionBlanket * 0.55));
    destinationMasksTexture.Store(pixelCoordinate,
                                  float4(updatedRockExposure, updatedSharpness, updatedIncision, originalMasks.w));
}
