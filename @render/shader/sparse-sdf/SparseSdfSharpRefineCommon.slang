// Cohesive shared helpers (321 lines) for the split zero-spill indirect close-range (< 28 m) sharp geometry refiners
// (RefineColumnarSharpSparseSdf & RefineFacetedSharpSparseSdf): tile decode, compact scalar mantle terms with basal
// gravitational contact aprons, and refined depth/payload + precomputed word0 commit (zero duplication, zero VRAM).
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer SharpTileRecordsBufferType;
#else
typedef StructuredBuffer<SparseSdfSharpTileRecord> SharpTileRecordsBufferType;
#endif

struct SharpTilePixelContext {
    bool valid;
    uint2 pixelCoordinate;
    uint pixelLinearIndex;
    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    float3 coarseHitPointMeters;
    float coarseRayDistanceMeters;
    float nearPlaneMeters;
    float pixelConeRadiusMeters;
};

struct SharpMantleScalarTerms {
    float talusDepositMeters;
    float talusBlendWeight;
    float soilCapMeters;
    float snowDepositMeters;
};

SparseSdfSharpTileRecord loadSharpTileRecordAtSlot(SharpTileRecordsBufferType sharpTileRecordsBuffer, uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return sharpTileRecordsBuffer.Load<SparseSdfSharpTileRecord>(slotIndex * 16u);
#else
    return sharpTileRecordsBuffer[slotIndex];
#endif
}

bool tryDecodeSharpTilePixel(uint tileRecordSlotIndex, uint2 groupThreadIdentifier,
                             SharpTileRecordsBufferType sharpTileRecordsBuffer,
                             RWStructuredBuffer<uint> visibilityDepthBuffer,
                             RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer,
                             VisibilityCameraFrameUniforms cameraFrame, PlanetSurfaceUniforms surfaceUniforms,
                             out SharpTilePixelContext pixelOut) {
    pixelOut = (SharpTilePixelContext)0;
    pixelOut.valid = false;
    const SparseSdfSharpTileRecord tileRecord = loadSharpTileRecordAtSlot(sharpTileRecordsBuffer, tileRecordSlotIndex);
    const uint localBitIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    const uint activeBit = localBitIndex < 32u ? ((tileRecord.pixelMaskLow >> localBitIndex) & 1u)
                                               : ((tileRecord.pixelMaskHigh >> (localBitIndex - 32u)) & 1u);
    if (activeBit == 0u) {
        return false;
    }

    const uint2 tileCoordinate =
        uint2(tileRecord.packedTileCoordinate & 0xFFFFu, (tileRecord.packedTileCoordinate >> 16u) & 0xFFFFu);
    const uint2 threadCoordinate = tileCoordinate * 8u + groupThreadIdentifier;
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    if (threadCoordinate.x >= viewportExtent.x || threadCoordinate.y >= viewportExtent.y) {
        return false;
    }
    const uint2 pixelCoordinate = threadCoordinate + cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidth || pixelCoordinate.y >= targetHeight) {
        return false;
    }

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint existingDepthBits = visibilityDepthBuffer[pixelLinearIndex];
    if (existingDepthBits == 0u) {
        return false;
    }

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, rayOriginChartMeters,
                                           rayDirectionChartUnit);

    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float linearViewDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(existingDepthBits), nearPlaneMeters, farPlaneMeters);
    const float3 coarseHitPointMeters = reconstructChartCoordinatesFromEyeRelative(
        rayFrame.centerRay * linearViewDepthMeters, surfaceUniforms.eyeMetersAndRadius);
    const float coarseRayDistanceMeters =
        max(dot(coarseHitPointMeters - rayOriginChartMeters, rayDirectionChartUnit), nearPlaneMeters);
    const float eyeDistanceMeters = max(length(rayFrame.centerRay * linearViewDepthMeters), 1.0e-4);

    pixelOut.valid = true;
    pixelOut.pixelCoordinate = pixelCoordinate;
    pixelOut.pixelLinearIndex = pixelLinearIndex;
    pixelOut.rayOriginChartMeters = rayOriginChartMeters;
    pixelOut.rayDirectionChartUnit = rayDirectionChartUnit;
    pixelOut.coarseHitPointMeters = coarseHitPointMeters;
    pixelOut.coarseRayDistanceMeters = coarseRayDistanceMeters;
    pixelOut.nearPlaneMeters = nearPlaneMeters;
    pixelOut.pixelConeRadiusMeters =
        max(eyeDistanceMeters * (length(rayFrame.rayDerivativeX) + length(rayFrame.rayDerivativeY)) * 0.5 /
                max(length(rayFrame.centerRay), 1.0e-4),
            1.0e-3);
    return true;
}

SharpMantleScalarTerms computeSharpMantleScalarTerms(SparseSdfGridUniforms grid, float3 hitPointMeters,
                                                     GpuColumnContextCell columnContext,
                                                     GpuGeologicalStackRecipe recipe, float slopeGradient,
                                                     float columnarWeight) {
    SharpMantleScalarTerms terms;
    terms.talusDepositMeters = 0.0;
    terms.talusBlendWeight = 0.0;
    terms.soilCapMeters = 0.0;
    terms.snowDepositMeters = 0.0;

    const float fluidMask = saturate(columnContext.macroCoupling.x);
    if (fluidMask >= 0.99) {
        return terms;
    }
    const float talusThickness = max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * columnarWeight);
    const float talusReposeTangent = max(recipe.pass4And5Talus.z, 0.35);
    const float debrisCover = saturate(columnContext.macroCoupling.y);
    const float talusActivity =
        max(smoothstep(0.18, 0.42, slopeGradient) *
                (1.0 - smoothstep(talusReposeTangent * 0.82, talusReposeTangent * 1.14, slopeGradient)) * 0.85,
            debrisCover) *
        (1.0 - fluidMask);
    if (talusThickness > 0.05 && talusActivity > 0.02) {
        const float screeNoise =
            clamp(0.70 + 0.30 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, hitPointMeters, 26, 0xE5D6B7u),
                  0.40, 1.0);
        terms.talusDepositMeters = talusThickness * talusActivity * screeNoise;
        terms.talusBlendWeight = smoothstep(0.02, 0.72, talusActivity) * smoothstep(0.05, 0.18, talusThickness);
    }

    const float soilCapThickness =
        min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float thermalSoilGate = smoothstep(255.0, 272.0, temperatureKelvin) *
                                  (1.0 - smoothstep(340.0, 360.0, temperatureKelvin));
    if (soilCapThickness > 0.02 && saturate(columnContext.gatesAndExposure.x) > 0.02 && thermalSoilGate > 0.02) {
        terms.soilCapMeters = soilCapThickness * (1.0 - smoothstep(0.42, 0.88, slopeGradient)) *
                              saturate(columnContext.gatesAndExposure.x) * thermalSoilGate * (1.0 - fluidMask);
    }

    const float snowThickness =
        min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        const float snowDrift =
            0.70 + 0.30 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, hitPointMeters, 65, 0xF6E7C8u);
        terms.snowDepositMeters =
            snowThickness * snowColdGate * (1.0 - smoothstep(0.65, 1.22, slopeGradient)) * snowDrift * (1.0 - fluidMask);
    }
    return terms;
}

float applySharpScalarMantleMeters(float sculptedDistanceMeters, float baseSignedDistanceMeters,
                                   SharpMantleScalarTerms mantleTerms, float stackWeight, float carvingEnvelope) {
    float groundMantleSignedDistanceMeters = baseSignedDistanceMeters;
    const float surfaceProximity = smoothstep(-4.5, -0.5, baseSignedDistanceMeters);
    if (mantleTerms.talusDepositMeters > 1.0e-4) {
        const float talusSignedDistanceMeters =
            max(baseSignedDistanceMeters, sculptedDistanceMeters) -
            min(mantleTerms.talusDepositMeters, 0.75) * carvingEnvelope * surfaceProximity;
        const float talusFilletRadius =
            computeBasalMantleContactFilletRadiusMeters(baseSignedDistanceMeters, 0.24, 0.44) *
            mantleTerms.talusBlendWeight;
        const float merged =
            polynomialSmoothMin(sculptedDistanceMeters, talusSignedDistanceMeters, max(talusFilletRadius, 1.0e-3));
        sculptedDistanceMeters = merged;
        groundMantleSignedDistanceMeters = min(groundMantleSignedDistanceMeters, talusSignedDistanceMeters);
    }
    if (mantleTerms.soilCapMeters > 1.0e-4) {
        const float effectiveSoilMeters = mantleTerms.soilCapMeters * carvingEnvelope * surfaceProximity;
        const float soilSignedDistanceMeters =
            max(groundMantleSignedDistanceMeters, sculptedDistanceMeters) - effectiveSoilMeters;
        const float soilBasalFilletScale =
            computeBasalMantleContactFilletRadiusMeters(baseSignedDistanceMeters, 2.0, 3.2);
        sculptedDistanceMeters = polynomialSmoothMin(sculptedDistanceMeters, soilSignedDistanceMeters,
                                                     min(0.38, effectiveSoilMeters * soilBasalFilletScale));
    }
    if (mantleTerms.snowDepositMeters > 1.0e-4) {
        sculptedDistanceMeters = polynomialSmoothMin(
            sculptedDistanceMeters, sculptedDistanceMeters - mantleTerms.snowDepositMeters * 0.45,
            min(0.18, mantleTerms.snowDepositMeters * 2.0));
    }
    const float worldLockedSignedDistanceMeters =
        lerp(baseSignedDistanceMeters, sculptedDistanceMeters, stackWeight);
    return lerp(baseSignedDistanceMeters, worldLockedSignedDistanceMeters, carvingEnvelope);
}

void commitSharpFallbackPrecomputeTag(WTexture2D<uint2> visibilityPayloadTexture,
                                      RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer,
                                      SharpTilePixelContext pixel, uint fallbackPrecomputeTag) {
    if (fallbackPrecomputeTag == 0u) {
        return;
    }
    const uint coarseRingIndex = pixel.coarseRayDistanceMeters < 16.0 ? 0u : 1u;
    visibilityPayloadTexture.Store(
        pixel.pixelCoordinate,
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) |
                  (coarseRingIndex & sparseSdfPayloadRingMask) | sparseSdfPayloadSharpAnalyticalFlag,
              asuint(pixel.coarseRayDistanceMeters)));
    resolvedSurfaceBuffer[pixel.pixelLinearIndex].word0.w = fallbackPrecomputeTag;
}

void commitRefinedSharpDepthAndSample(PlanetSurfaceUniforms surfaceUniforms,
                                      WTexture2D<uint2> visibilityPayloadTexture,
                                      RWStructuredBuffer<uint> visibilityDepthBuffer,
                                      RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer,
                                      SharpTilePixelContext pixel, float refinedRayDistanceMeters,
                                      float3 hitChartNormalUnit, float creviceProximity, float exposedBlockRockMask,
                                      float blockAlbedoModulation, float blockMineralTintBias,
                                      float pass4BSignedDistanceMeters) {
    float committedRayDistanceMeters = pixel.coarseRayDistanceMeters;
    if (abs(refinedRayDistanceMeters - pixel.coarseRayDistanceMeters) > 1.0e-3) {
        const float3 finalHitPointMeters =
            pixel.rayOriginChartMeters + pixel.rayDirectionChartUnit * refinedRayDistanceMeters;
        float3 unusedOutward;
        const float3 refinedEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
            surfaceUniforms, finalHitPointMeters.xz, finalHitPointMeters.y, unusedOutward);
        const float4 clipPosition = mul(surfaceUniforms.viewProjection, float4(refinedEyeRelativeMeters, 1.0));
        const float refinedDeviceDepth = clipPosition.w > 1.0e-5 ? (clipPosition.z / clipPosition.w) : 0.0;
        if (refinedDeviceDepth > 0.0) {
            visibilityDepthBuffer[pixel.pixelLinearIndex] = asuint(refinedDeviceDepth);
            committedRayDistanceMeters = refinedRayDistanceMeters;
        }
    }
    const uint committedRingIndex = committedRayDistanceMeters < 16.0 ? 0u : 1u;
    visibilityPayloadTexture.Store(
        pixel.pixelCoordinate,
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) |
                  (committedRingIndex & sparseSdfPayloadRingMask) | sparseSdfPayloadSharpAnalyticalFlag,
              asuint(committedRayDistanceMeters)));

    resolvedSurfaceBuffer[pixel.pixelLinearIndex].word0 = uint4(
        packOctahedralUnitNormalSnorm16(hitChartNormalUnit),
        packUnorm8x4Words(float4(creviceProximity, exposedBlockRockMask,
                                 saturate((blockAlbedoModulation - 0.5) * (1.0 / 1.5)),
                                 saturate(0.5 + 0.5 * blockMineralTintBias))),
        asuint(pass4BSignedDistanceMeters), sparseSdfSharpPrecomputeValidTag);
}

void prepareSharpForwardDifferenceParameters(SharpTilePixelContext pixel, out float crossfadeWeightOut,
                                             out float gradientStepMetersOut, out float3 axisSignOut) {
    crossfadeWeightOut = smoothstep(
        sparseSdfSharpAnalyticalCrossfadeStartMeters, sparseSdfSharpAnalyticalCutoffMeters,
        pixel.coarseRayDistanceMeters);
    gradientStepMetersOut = clamp(pixel.pixelConeRadiusMeters * 0.45, 0.004, 0.024);
    axisSignOut = float3(pixel.rayDirectionChartUnit.x >= 0.0 ? -1.0 : 1.0,
                         pixel.rayDirectionChartUnit.y >= 0.0 ? -1.0 : 1.0,
                         pixel.rayDirectionChartUnit.z >= 0.0 ? -1.0 : 1.0);
}

void prepareSharpMantleAndForwardPass(SparseSdfGridUniforms grid, SharpTilePixelContext pixel,
                                      GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                      float slopeGradient, float columnarWeight, float pass4BSignedDistanceMeters,
                                      float baseSignedDistanceMeters, float stackWeight, float carvingEnvelope,
                                      out SharpMantleScalarTerms mantleTermsOut, out float centerDistanceMetersOut,
                                      out float crossfadeWeightOut, out float gradientStepMetersOut,
                                      out float3 axisSignOut, out float fluidMaskOut) {
    mantleTermsOut = computeSharpMantleScalarTerms(
        grid, pixel.coarseHitPointMeters, columnContext, recipe, slopeGradient, columnarWeight);
    centerDistanceMetersOut = applySharpScalarMantleMeters(
        pass4BSignedDistanceMeters, baseSignedDistanceMeters, mantleTermsOut, stackWeight, carvingEnvelope);
    prepareSharpForwardDifferenceParameters(pixel, crossfadeWeightOut, gradientStepMetersOut, axisSignOut);
    fluidMaskOut = saturate(columnContext.macroCoupling.x);
}

void finalizeSharpForwardDifferenceAndCommit(PlanetSurfaceUniforms surfaceUniforms,
                                             WTexture2D<uint2> visibilityPayloadTexture,
                                             RWStructuredBuffer<uint> visibilityDepthBuffer,
                                             RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer,
                                             SharpTilePixelContext pixel, float centerDistanceMeters,
                                             float3 axisSampleDistancesMeters, float3 axisSign,
                                             float gradientStepMeters, float crossfadeWeight, float creviceProximity,
                                             float exposedBlockRockMask, float blockAlbedoModulation,
                                             float blockMineralTintBias, float pass4BSignedDistanceMeters,
                                             float maximumNewtonStepMeters = 0.22,
                                             uint fallbackPrecomputeTag = sparseSdfSharpPrecomputeSmoothTurfTag) {
    const float3 rawNormalChart = float3((axisSampleDistancesMeters.x - centerDistanceMeters) * axisSign.x,
                                         (axisSampleDistancesMeters.y - centerDistanceMeters) * axisSign.y,
                                         (axisSampleDistancesMeters.z - centerDistanceMeters) * axisSign.z);
    const float normalLength = length(rawNormalChart);
    if (normalLength <= 1.0e-5) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
        return;
    }
    const float3 hitChartNormalUnit = rawNormalChart / normalLength;
    // Reject inverted back-facing analytical normals on thin overhangs/recesses so Resolve keeps smooth brick normals.
    if (dot(hitChartNormalUnit, -pixel.rayDirectionChartUnit) < -0.15) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
        return;
    }

    // Strictly C^1-smooth grazing & residual attenuation eliminates discontinuous Newton depth jumps and GTAO moire!
    float refinedRayDistanceMeters = pixel.coarseRayDistanceMeters;
    const float directionalDerivative = dot(rawNormalChart, pixel.rayDirectionChartUnit) / gradientStepMeters;
    const float grazingFade = 1.0 - smoothstep(-0.48, -0.18, directionalDerivative);
    const float residualFade = 1.0 - smoothstep(0.16, 0.36, abs(centerDistanceMeters));
    const float projectionWeight = (1.0 - crossfadeWeight) * grazingFade * residualFade;
    if (projectionWeight > 1.0e-3 && maximumNewtonStepMeters > 1.0e-3) {
        const float safeDerivative = min(directionalDerivative, -0.18);
        const float newtonStepMeters =
            clamp(-centerDistanceMeters / safeDerivative, -maximumNewtonStepMeters, maximumNewtonStepMeters);
        refinedRayDistanceMeters =
            max(pixel.nearPlaneMeters, pixel.coarseRayDistanceMeters + newtonStepMeters * projectionWeight);
    }

    commitRefinedSharpDepthAndSample(
        surfaceUniforms, visibilityPayloadTexture, visibilityDepthBuffer, resolvedSurfaceBuffer, pixel,
        refinedRayDistanceMeters, hitChartNormalUnit, creviceProximity, exposedBlockRockMask, blockAlbedoModulation,
        blockMineralTintBias, pass4BSignedDistanceMeters);
}
