// Shared std140 GPU schemas, adaptive quadtree patch layout, Reverse-Z projection, frustum culling, and exact FP32
// bilinear elevation sampling for the 10x10 km macro landscape renderer in @catalog.
#pragma once

#include "landform-sculpture/FoldedSlabReliefField.slang"

static const uint catalogMacroHeightfieldDimension = 2048u;
static const uint catalogMacroPatchQuadsPerSide = 16u;
static const uint catalogMacroPatchGridPointsPerSide = 17u;
static const uint catalogMacroPatchSurfaceVertexCount = 289u;
static const uint catalogMacroPatchSkirtVertexCount = 64u;
static const uint catalogMacroPatchTotalVertexCount = 353u;
static const uint catalogMacroPatchTotalIndexCount = 2304u;
static const uint catalogMacroRootGridSide = 8u;
static const uint catalogMacroMaximumSubdivideLevel = 8u;
static const uint catalogMacroMaximumQueueNodes = 16384u;
static const uint catalogMacroMaximumLeafPatches = 16384u;
static const float catalogMacroDomainSpanMeters = 10000.0;
static const float catalogMacroNearPlaneMeters = 1.5;

// Matches C++ CatalogMacroLandscapeUniforms (320 bytes, 20 x 16B std140).
struct CatalogMacroLandscapeUniforms {
    float4 cameraOriginAndVerticalHalfTangent;
    float4 cameraForwardAndExposureScale;
    float4 cameraRightUnitAndAspectRatio;
    float4 cameraUpUnitAndViewportHeightPixels;
    float4 sunDirectionAndElevationSine;
    float4 sunIrradianceOverPiAndWetness;
    float4 skyZenithIrradianceAndClayEnabled;
    float4 skyHorizonIrradianceAndNearPlaneMeters;
    float4 groundBounceIrradianceAndTargetPixels;
    float4 viewportOriginAndSizePixels;
    float4 frustumPlanes[6];
    uint4 shadingAndBudgetFlags;
    float4 aerialPerspectiveParameters;
    float4 sculptureTuningParameters;
    float4 reservedParameters;
};

// Matches C++ CatalogMacroSubdivideUniforms (16 bytes, std140).
struct CatalogMacroSubdivideUniforms {
    uint4 passModeLevelAndLimits;
};

// 16-byte adaptive quadtree patch record: (westMeters, northMeters, edgeSpanMeters, subdivisionLevelFloat).
struct CatalogMacroQuadtreeNode {
    float4 originEdgeAndLevel;
};

float2 domainHorizontalToCacheNormalized(float2 domainHorizontalMeters) {
    return (domainHorizontalMeters + float2(foldedSlabDomainHalfExtentMeters, foldedSlabDomainHalfExtentMeters)) *
           (1.0 / catalogMacroDomainSpanMeters);
}

float2 cacheNormalizedToDomainHorizontal(float2 normalizedCoordinates) {
    return normalizedCoordinates * catalogMacroDomainSpanMeters -
           float2(foldedSlabDomainHalfExtentMeters, foldedSlabDomainHalfExtentMeters);
}

float4 sampleGridTexelNearest(Sampler2D targetTexture, int2 texelCoordinate, uint gridDimension) {
    const int maximumIndex = int(gridDimension - 1u);
    const int2 clamped = clamp(texelCoordinate, int2(0, 0), int2(maximumIndex, maximumIndex));
    const float inverseDimension = 1.0 / float(gridDimension);
    return targetTexture.SampleLevel((float2(clamped) + float2(0.5, 0.5)) * inverseDimension, 0.0);
}

float4 sampleMacroTexelNearest(Sampler2D targetTexture, int2 texelCoordinate) {
    return sampleGridTexelNearest(targetTexture, texelCoordinate, catalogMacroHeightfieldDimension);
}

// Exact FP32 bilinear sampling from R32_FLOAT elevation texture via 4 nearest texel center samples
// (zero float16 quantization, zero float32 hardware linear-filter requirement, bit-identical across all LOD levels).
float sampleMacroElevationFp32Bilinear(Sampler2D elevationTexture, float2 domainHorizontalMeters) {
    const float maxTexelFloat = float(catalogMacroHeightfieldDimension - 1u);
    const float2 texelCoordinate = saturate(domainHorizontalToCacheNormalized(domainHorizontalMeters)) * maxTexelFloat;
    const int2 baseTexel = int2(floor(texelCoordinate));
    const float2 fraction = texelCoordinate - float2(baseTexel);

    const float elevation00 = sampleMacroTexelNearest(elevationTexture, baseTexel).x;
    const float elevation10 = sampleMacroTexelNearest(elevationTexture, baseTexel + int2(1, 0)).x;
    const float elevation01 = sampleMacroTexelNearest(elevationTexture, baseTexel + int2(0, 1)).x;
    const float elevation11 = sampleMacroTexelNearest(elevationTexture, baseTexel + int2(1, 1)).x;
    const float rowLow = lerp(elevation00, elevation10, fraction.x);
    const float rowHigh = lerp(elevation01, elevation11, fraction.x);
    return lerp(rowLow, rowHigh, fraction.y);
}

float sampleMacroElevationFp32Nearest(Sampler2D elevationTexture, float2 domainHorizontalMeters) {
    const float maxTexelFloat = float(catalogMacroHeightfieldDimension - 1u);
    const float2 texelCoordinate = saturate(domainHorizontalToCacheNormalized(domainHorizontalMeters)) * maxTexelFloat;
    return sampleMacroTexelNearest(elevationTexture, int2(round(texelCoordinate))).x;
}

void computeCubicBSplineWeights(float2 fraction, out float2 weight0Out, out float2 weight1Out, out float2 weight2Out,
                                out float2 weight3Out) {
    const float2 fractionSquared = fraction * fraction;
    const float2 fractionCubed = fractionSquared * fraction;
    const float2 oneMinus = float2(1.0, 1.0) - fraction;

    weight0Out = (1.0 / 6.0) * oneMinus * oneMinus * oneMinus;
    weight1Out = (1.0 / 6.0) * (3.0 * fractionCubed - 6.0 * fractionSquared + float2(4.0, 4.0));
    weight2Out = (1.0 / 6.0) * (-3.0 * fractionCubed + 3.0 * fractionSquared + 3.0 * fraction + float2(1.0, 1.0));
    weight3Out = (1.0 / 6.0) * fractionCubed;
}

// Exact 16-tap FP32 Cubic B-Spline sampling from any square R32_FLOAT grid (C2-smooth, zero overshoot).
float sampleGridFp32Cubic(Sampler2D targetTexture, float2 normalizedCoordinates, uint gridDimension) {
    const float maximumTexelFloat = float(gridDimension - 1u);
    const float2 texelCoordinate = saturate(normalizedCoordinates) * maximumTexelFloat;
    const int2 baseTexel = int2(floor(texelCoordinate));
    float2 weight0 = float2(0.0, 0.0);
    float2 weight1 = float2(0.0, 0.0);
    float2 weight2 = float2(0.0, 0.0);
    float2 weight3 = float2(0.0, 0.0);
    computeCubicBSplineWeights(texelCoordinate - float2(baseTexel), weight0, weight1, weight2, weight3);
    const float weightsEast[4] = {weight0.x, weight1.x, weight2.x, weight3.x};
    const float weightsSouth[4] = {weight0.y, weight1.y, weight2.y, weight3.y};
    float weightedElevation = 0.0;
    [unroll]
    for (int rowOffset = -1; rowOffset <= 2; ++rowOffset) {
        float rowElevation = 0.0;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 2; ++columnOffset) {
            rowElevation += sampleGridTexelNearest(targetTexture, baseTexel + int2(columnOffset, rowOffset), gridDimension).x *
                            weightsEast[columnOffset + 1];
        }
        weightedElevation += rowElevation * weightsSouth[rowOffset + 1];
    }
    return weightedElevation;
}

float sampleMacroElevationFp32Cubic(Sampler2D elevationTexture, float2 domainHorizontalMeters) {
    return sampleGridFp32Cubic(elevationTexture, domainHorizontalToCacheNormalized(domainHorizontalMeters),
                               catalogMacroHeightfieldDimension);
}

float resolveMacroRegimeDipTangent(uint reliefRegimeIndex) {
    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) { return 0.14; }
    if (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) { return 0.45; }
    if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) { return 0.38; }
    return 0.72;
}

// Fast 4-bilinear-tap cubic B-spline filter for RGBA16F normal+AO cache at close-up (eliminates 4.88 m bilinear diamonds).
float4 sampleMacroAttributesCubic(Sampler2D attributeTexture, float2 domainHorizontalMeters) {
    const float dimension = float(catalogMacroHeightfieldDimension);
    const float inverseDimension = 1.0 / dimension;
    const float2 normalized = saturate(domainHorizontalToCacheNormalized(domainHorizontalMeters));
    const float2 texelSpace = normalized * (dimension - 1.0) + float2(0.5, 0.5);
    const float2 centerTexel = floor(texelSpace - float2(0.5, 0.5)) + float2(0.5, 0.5);
    float2 weight0 = float2(0.0, 0.0);
    float2 weight1 = float2(0.0, 0.0);
    float2 weight2 = float2(0.0, 0.0);
    float2 weight3 = float2(0.0, 0.0);
    computeCubicBSplineWeights(texelSpace - centerTexel, weight0, weight1, weight2, weight3);

    const float2 pairLow = weight0 + weight1;
    const float2 pairHigh = weight2 + weight3;
    const float2 sampleCoordinateLow =
        (centerTexel - float2(1.0, 1.0) + weight1 / max(pairLow, float2(1.0e-5, 1.0e-5))) * inverseDimension;
    const float2 sampleCoordinateHigh =
        (centerTexel + float2(1.0, 1.0) + weight3 / max(pairHigh, float2(1.0e-5, 1.0e-5))) * inverseDimension;

    const float4 sample00 = attributeTexture.SampleLevel(saturate(float2(sampleCoordinateLow.x, sampleCoordinateLow.y)), 0.0);
    const float4 sample10 = attributeTexture.SampleLevel(saturate(float2(sampleCoordinateHigh.x, sampleCoordinateLow.y)), 0.0);
    const float4 sample01 = attributeTexture.SampleLevel(saturate(float2(sampleCoordinateLow.x, sampleCoordinateHigh.y)), 0.0);
    const float4 sample11 = attributeTexture.SampleLevel(saturate(float2(sampleCoordinateHigh.x, sampleCoordinateHigh.y)), 0.0);
    return (sample00 * pairLow.x + sample10 * pairHigh.x) * pairLow.y +
           (sample01 * pairLow.x + sample11 * pairHigh.x) * pairHigh.y;
}

float4 projectWorldPointReverseZ(CatalogMacroLandscapeUniforms uniforms, float3 worldPointMeters) {
    const float3 relativePoint = worldPointMeters - uniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float viewRight = dot(relativePoint, uniforms.cameraRightUnitAndAspectRatio.xyz);
    const float viewUp = dot(relativePoint, uniforms.cameraUpUnitAndViewportHeightPixels.xyz);
    const float viewForward = dot(relativePoint, uniforms.cameraForwardAndExposureScale.xyz);
    const float verticalHalfTangent = uniforms.cameraOriginAndVerticalHalfTangent.w;
    const float aspectRatio = uniforms.cameraRightUnitAndAspectRatio.w;
    const float nearPlaneMeters = uniforms.skyHorizonIrradianceAndNearPlaneMeters.w;
    return float4(
        viewRight / max(verticalHalfTangent * aspectRatio, 1.0e-4),
        viewUp / max(verticalHalfTangent, 1.0e-4),
        nearPlaneMeters,
        viewForward);
}

bool testAxisAlignedBoxAgainstFrustum(CatalogMacroLandscapeUniforms uniforms, float3 boxMinimumMeters,
                                      float3 boxMaximumMeters) {
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = uniforms.frustumPlanes[planeIndex];
        const float3 positiveVertex = float3(
            plane.x >= 0.0 ? boxMaximumMeters.x : boxMinimumMeters.x,
            plane.y >= 0.0 ? boxMaximumMeters.y : boxMinimumMeters.y,
            plane.z >= 0.0 ? boxMaximumMeters.z : boxMinimumMeters.z);
        if (dot(plane.xyz, positiveVertex) + plane.w < 0.0) {
            return false;
        }
    }
    return true;
}

void decodeMacroPatchVertexIndices(uint vertexIdentifier, out uint eastIndexOut, out uint southIndexOut,
                                   out bool isSkirtOut) {
    if (vertexIdentifier < catalogMacroPatchSurfaceVertexCount) {
        eastIndexOut = vertexIdentifier % catalogMacroPatchGridPointsPerSide;
        southIndexOut = vertexIdentifier / catalogMacroPatchGridPointsPerSide;
        isSkirtOut = false;
        return;
    }
    isSkirtOut = true;
    const uint skirtOffset = vertexIdentifier - catalogMacroPatchSurfaceVertexCount;
    if (skirtOffset < catalogMacroPatchQuadsPerSide) {
        eastIndexOut = skirtOffset;
        southIndexOut = 0u;
    } else if (skirtOffset < 2u * catalogMacroPatchQuadsPerSide) {
        eastIndexOut = catalogMacroPatchQuadsPerSide;
        southIndexOut = skirtOffset - catalogMacroPatchQuadsPerSide;
    } else if (skirtOffset < 3u * catalogMacroPatchQuadsPerSide) {
        eastIndexOut = catalogMacroPatchQuadsPerSide - (skirtOffset - 2u * catalogMacroPatchQuadsPerSide);
        southIndexOut = catalogMacroPatchQuadsPerSide;
    } else {
        eastIndexOut = 0u;
        southIndexOut = catalogMacroPatchQuadsPerSide - (skirtOffset - 3u * catalogMacroPatchQuadsPerSide);
    }
}

float3 evaluateMacroSkyBackdropRadiance(CatalogMacroLandscapeUniforms uniforms, float3 rayDirectionUnit) {
    const float verticalSine = rayDirectionUnit.y;
    const bool clayModeEnabled = uniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    const float3 zenithColor =
        clayModeEnabled ? float3(0.16, 0.21, 0.29) : (uniforms.skyZenithIrradianceAndClayEnabled.xyz * 0.88);
    const float3 horizonColor =
        clayModeEnabled ? float3(0.39, 0.43, 0.48) : (uniforms.skyHorizonIrradianceAndNearPlaneMeters.xyz * 0.96);
    const float3 lowerBackdropColor =
        clayModeEnabled ? float3(0.14, 0.16, 0.19) : (uniforms.groundBounceIrradianceAndTargetPixels.xyz * 0.65);

    float3 skyRadiance = verticalSine >= 0.0
        ? lerp(horizonColor, zenithColor, pow(saturate(verticalSine), 0.54))
        : lerp(horizonColor * 0.72, lowerBackdropColor, pow(saturate(-verticalSine), 0.44));

    const float sunCosine = saturate(dot(rayDirectionUnit, uniforms.sunDirectionAndElevationSine.xyz));
    const float broadHalo = pow(sunCosine, 12.0) * (clayModeEnabled ? 0.08 : 0.14);
    const float solarDiscGlow = pow(sunCosine, 240.0) * (clayModeEnabled ? 0.35 : 0.75);
    const float3 sunTint = clayModeEnabled ? float3(1.0, 0.97, 0.92) : uniforms.sunIrradianceOverPiAndWetness.xyz;
    skyRadiance += sunTint * (broadHalo + solarDiscGlow) * smoothstep(-0.06, 0.08, verticalSine);
    return max(skyRadiance, float3(0.0, 0.0, 0.0));
}
