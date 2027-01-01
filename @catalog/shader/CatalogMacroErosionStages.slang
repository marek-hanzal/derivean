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

void evaluateHighResolutionSlopeAndConvexity(Sampler2D highBaseElevationTexture, int2 highTexel, uint gridDimension,
                                             float originalElevationMeters, float fineSpacingMeters,
                                             out float fineSlopeOut, out float fineConvexityMetersOut) {
    const float eastMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, highTexel + int2(1, 0), gridDimension).x;
    const float westMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, highTexel + int2(-1, 0), gridDimension).x;
    const float southMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, highTexel + int2(0, 1), gridDimension).x;
    const float northMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, highTexel + int2(0, -1), gridDimension).x;
    fineSlopeOut =
        length(float2(eastMeters - westMeters, southMeters - northMeters)) / max(2.0 * fineSpacingMeters, 1.0);
    fineConvexityMetersOut =
        originalElevationMeters - 0.25 * (eastMeters + westMeters + southMeters + northMeters);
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
    const int2 highTexel = int2(pixelCoordinate);
    const float originalElevationMeters =
        sampleErosionTexelNearest(highBaseElevationTexture, highTexel, gridDimension).x;
    const float coarseDeltaMeters =
        sampleCoarseElevationDeltaCubic(sourceElevationTexture, referenceElevationTexture, normalizedCoordinates);
    const float4 coarseFlowState = sampleCoarseFlowBilinear(sourceFlowTexture, normalizedCoordinates);
    const float boundaryGuard =
        1.0 - smoothstep(0.475, 0.498, max(abs(normalizedCoordinates.x - 0.5), abs(normalizedCoordinates.y - 0.5)));

    // For Regime 2 stepped tabular blocks, gate the 512->2048 coarse delta strictly to smooth open talus slopes using
    // exact high-resolution slope and convexity so coarse B-spline support NEVER smears upward rim lips or zipper
    // artifacts onto sharp caprock brows, flat-tilted stone benches, sheer cliffs, or trench rims.
    // For Regime 3 caldera cone massif, suppress coarse B-spline smearing on sharp convex rim brows and sheer inner
    // collapse headwalls while keeping full two-level erosion on outer radial barrancos and ring-plain fans.
    float regimeUpsampleGate = 1.0;
    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        float fineSlope = 0.0;
        float fineConvexityMeters = 0.0;
        evaluateHighResolutionSlopeAndConvexity(highBaseElevationTexture, highTexel, gridDimension,
                                                originalElevationMeters, catalogMacroDomainSpanMeters * inverseSpan,
                                                fineSlope, fineConvexityMeters);
        regimeUpsampleGate = smoothstep(0.26, 0.42, fineSlope) * (1.0 - smoothstep(0.68, 0.94, fineSlope)) *
                             (1.0 - smoothstep(0.05, 0.26, fineConvexityMeters)) *
                             smoothstep(56.0, 125.0, originalElevationMeters);
    } else if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) {
        float fineSlope = 0.0;
        float fineConvexityMeters = 0.0;
        evaluateHighResolutionSlopeAndConvexity(highBaseElevationTexture, highTexel, gridDimension,
                                                originalElevationMeters, catalogMacroDomainSpanMeters * inverseSpan,
                                                fineSlope, fineConvexityMeters);
        const float rimBrowSuppression = 1.0 - smoothstep(0.08, 0.34, fineConvexityMeters);
        const float steepHeadwallSuppression = 1.0 - smoothstep(0.82, 1.24, fineSlope);
        regimeUpsampleGate = rimBrowSuppression * steepHeadwallSuppression;
    }

    const float preservedWaterScale = (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) ? 0.25 : 0.58;
    destinationElevationTexture.Store(
        pixelCoordinate, max(originalElevationMeters + coarseDeltaMeters * boundaryGuard * regimeUpsampleGate, 8.0));
    destinationFlowTexture.Store(
        pixelCoordinate,
        float4(coarseFlowState.x * preservedWaterScale, coarseFlowState.y * 0.22 * regimeUpsampleGate,
               coarseFlowState.z * regimeUpsampleGate, coarseFlowState.w * regimeUpsampleGate));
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
