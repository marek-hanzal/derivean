// Cohesive canonical C^1 Hermite cross-tile overlap sampler for the live 2x2 GPU MesoSurfaceTilePool (262 lines;
// 20 km x 20 km window): shared across ApplyMesoSurfaceToClipmap, BuildGpuTerrainMeshlets, and visibility resolve,
// with 512 m cross-tile blending, 1,024 m outer perimeter fading, and sentinel-safe 4-tap water surface filtering.
#pragma once

// Matches C++ MesoTilePoolUniforms (64 bytes, 4 x 16B std140).
struct MesoTilePoolUniforms {
    float4 splitOriginAndSpans;
    float4 blendWidthsSpacingAndActive;
    uint4 quadrantLayerIndices;
    uint4 poolFlagsAndDimensions;
};

struct LiveMesoPoolQuadrantWeights {
    float4 normalizedWeights;
    float blendWeight;
};

struct LiveMesoElevationSample {
    float blendWeight;
    float elevationMeters;
    float3 normalChartUnit;
    float slopeMagnitude;
    float curvatureNormalized;
};

struct LiveMesoPhysicalMasksSample {
    float blendWeight;
    float4 primaryMasks;
    float4 secondaryMasks;
    float4 tertiaryMasks;
};

static const float liveMesoDryWaterThresholdMeters = -5.0e4;

uint resolveQuadrantLayerIndex(uint4 quadrantLayerIndices, uint quadrantIndex) {
    return (quadrantIndex == 0u) ? quadrantLayerIndices.x
           : (quadrantIndex == 1u) ? quadrantLayerIndices.y
           : (quadrantIndex == 2u) ? quadrantLayerIndices.z
                                   : quadrantLayerIndices.w;
}

float resolveQuadrantWeight(float4 weights, uint quadrantIndex) {
    return (quadrantIndex == 0u) ? weights.x
           : (quadrantIndex == 1u) ? weights.y
           : (quadrantIndex == 2u) ? weights.z
                                   : weights.w;
}

LiveMesoPoolQuadrantWeights evaluateLiveMesoPoolQuadrantWeights(MesoTilePoolUniforms poolUniforms,
                                                                float2 chartPositionMeters) {
    LiveMesoPoolQuadrantWeights result;
    result.normalizedWeights = float4(0.0, 0.0, 0.0, 0.0);
    result.blendWeight = 0.0;
    if (poolUniforms.blendWidthsSpacingAndActive.w < 0.5 || poolUniforms.poolFlagsAndDimensions.x == 0u) {
        return result;
    }

    const float2 relativeMeters = chartPositionMeters - poolUniforms.splitOriginAndSpans.xy;
    const float innerSpanMeters = poolUniforms.splitOriginAndSpans.z;
    if (abs(relativeMeters.x) >= innerSpanMeters || abs(relativeMeters.y) >= innerSpanMeters) {
        return result;
    }

    const float halfBlendMeters = max(poolUniforms.blendWidthsSpacingAndActive.x, 1.0);
    const float outerFadeMeters = max(poolUniforms.blendWidthsSpacingAndActive.y, 1.0);
    const uint validMask = poolUniforms.poolFlagsAndDimensions.x;
    const float4 validQuadrants = float4(((validMask & 1u) != 0u) ? 1.0 : 0.0, ((validMask & 2u) != 0u) ? 1.0 : 0.0,
                                         ((validMask & 4u) != 0u) ? 1.0 : 0.0, ((validMask & 8u) != 0u) ? 1.0 : 0.0);

    float envelopeFade = smoothstep(0.0, outerFadeMeters, innerSpanMeters - abs(relativeMeters.x)) *
                         smoothstep(0.0, outerFadeMeters, innerSpanMeters - abs(relativeMeters.y));
    if ((validMask & 1u) == 0u) { envelopeFade *= smoothstep(0.0, outerFadeMeters, max(relativeMeters.x, relativeMeters.y)); }
    if ((validMask & 2u) == 0u) { envelopeFade *= smoothstep(0.0, outerFadeMeters, max(-relativeMeters.x, relativeMeters.y)); }
    if ((validMask & 4u) == 0u) { envelopeFade *= smoothstep(0.0, outerFadeMeters, max(relativeMeters.x, -relativeMeters.y)); }
    if ((validMask & 8u) == 0u) { envelopeFade *= smoothstep(0.0, outerFadeMeters, max(-relativeMeters.x, -relativeMeters.y)); }
    if (envelopeFade <= 1.0e-5) { return result; }
    const float eastRamp = smoothstep(-halfBlendMeters, halfBlendMeters, relativeMeters.x);
    const float southRamp = smoothstep(-halfBlendMeters, halfBlendMeters, relativeMeters.y);
    const float4 rawWeights = float4((1.0 - eastRamp) * (1.0 - southRamp), eastRamp * (1.0 - southRamp),
                                     (1.0 - eastRamp) * southRamp, eastRamp * southRamp) * validQuadrants;
    const float weightSum = rawWeights.x + rawWeights.y + rawWeights.z + rawWeights.w;
    if (weightSum <= 1.0e-5) { return result; }
    result.normalizedWeights = rawWeights / weightSum;
    result.blendWeight = envelopeFade;
    return result;
}

float2 computeLiveMesoQuadrantTexelAlignedTextureCoordinate(MesoTilePoolUniforms poolUniforms,
                                                            float2 chartPositionMeters, uint quadrantIndex,
                                                            uint textureDimension) {
    const float halfInnerSpan = 0.5 * poolUniforms.splitOriginAndSpans.z;
    const float totalSpanMeters = max(poolUniforms.splitOriginAndSpans.w, 1.0);
    const float signEast = ((quadrantIndex & 1u) != 0u) ? 1.0 : -1.0;
    const float signSouth = ((quadrantIndex & 2u) != 0u) ? 1.0 : -1.0;
    const float2 quadrantCenter = poolUniforms.splitOriginAndSpans.xy + float2(signEast, signSouth) * halfInnerSpan;
    const float2 normalized = (chartPositionMeters - quadrantCenter) / totalSpanMeters + float2(0.5, 0.5);
    const float dimensionFloat = max(float(textureDimension), 2.0);
    const float halfTexel = 0.5 / dimensionFloat;
    return clamp((normalized * (dimensionFloat - 1.0) + float2(0.5, 0.5)) / dimensionFloat,
                 float2(halfTexel, halfTexel), float2(1.0 - halfTexel, 1.0 - halfTexel));
}

float sampleLiveMesoSingleHeight(Sampler2DArray elevationArray, MesoTilePoolUniforms poolUniforms,
                                 LiveMesoPoolQuadrantWeights weights, float2 chartPositionMeters) {
    const uint elevationDimension = max(poolUniforms.poolFlagsAndDimensions.z, 2u);
    float heightSum = 0.0;
    [unroll]
    for (uint quadrantIndex = 0u; quadrantIndex < 4u; ++quadrantIndex) {
        const float weight = resolveQuadrantWeight(weights.normalizedWeights, quadrantIndex);
        if (weight > 1.0e-5) {
            const float2 textureCoordinate = computeLiveMesoQuadrantTexelAlignedTextureCoordinate(
                poolUniforms, chartPositionMeters, quadrantIndex, elevationDimension);
            const uint layerIndex = resolveQuadrantLayerIndex(poolUniforms.quadrantLayerIndices, quadrantIndex);
            heightSum += elevationArray.SampleLevel(float3(textureCoordinate, float(layerIndex)), 0.0).x * weight;
        }
    }
    return heightSum;
}

float sampleLiveMesoElevationDeltaAndSlope(Sampler2DArray elevationDeltaArray, MesoTilePoolUniforms poolUniforms,
                                           float2 chartPositionMeters, float gradientStepMeters,
                                           out float blendWeightOut, out float deltaSlopeMagnitudeOut) {
    const LiveMesoPoolQuadrantWeights weights = evaluateLiveMesoPoolQuadrantWeights(poolUniforms, chartPositionMeters);
    blendWeightOut = weights.blendWeight;
    deltaSlopeMagnitudeOut = 0.0;
    if (weights.blendWeight <= 1.0e-5) {
        return 0.0;
    }
    const float stepMeters = max(gradientStepMeters, max(poolUniforms.blendWidthsSpacingAndActive.z, 2.0));
    const float centerDelta = sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters);
    const float eastDelta = sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters + float2(stepMeters, 0.0));
    const float westDelta = sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters - float2(stepMeters, 0.0));
    const float southDelta = sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters + float2(0.0, stepMeters));
    const float northDelta = sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters - float2(0.0, stepMeters));
    deltaSlopeMagnitudeOut = length(float2(eastDelta - westDelta, southDelta - northDelta)) / (2.0 * stepMeters);
    return centerDelta;
}

LiveMesoElevationSample sampleLiveMesoElevationAndNormal(Sampler2DArray elevationArray,
                                                         MesoTilePoolUniforms poolUniforms,
                                                         float2 chartPositionMeters, float gradientStepMeters) {
    LiveMesoElevationSample output;
    output.blendWeight = 0.0;
    output.elevationMeters = 0.0;
    output.normalChartUnit = float3(0.0, 1.0, 0.0);
    output.slopeMagnitude = 0.0;
    output.curvatureNormalized = 0.0;
    const LiveMesoPoolQuadrantWeights weights = evaluateLiveMesoPoolQuadrantWeights(poolUniforms, chartPositionMeters);
    if (weights.blendWeight <= 1.0e-5) {
        return output;
    }
    const float stepMeters = max(gradientStepMeters, max(poolUniforms.blendWidthsSpacingAndActive.z, 2.0));
    const float centerElevation = sampleLiveMesoSingleHeight(elevationArray, poolUniforms, weights, chartPositionMeters);
    const float eastElevation = sampleLiveMesoSingleHeight(elevationArray, poolUniforms, weights, chartPositionMeters + float2(stepMeters, 0.0));
    const float westElevation = sampleLiveMesoSingleHeight(elevationArray, poolUniforms, weights, chartPositionMeters - float2(stepMeters, 0.0));
    const float southElevation = sampleLiveMesoSingleHeight(elevationArray, poolUniforms, weights, chartPositionMeters + float2(0.0, stepMeters));
    const float northElevation = sampleLiveMesoSingleHeight(elevationArray, poolUniforms, weights, chartPositionMeters - float2(0.0, stepMeters));
    const float slopeEast = (eastElevation - westElevation) / (2.0 * stepMeters);
    const float slopeSouth = (southElevation - northElevation) / (2.0 * stepMeters);
    output.blendWeight = weights.blendWeight;
    output.elevationMeters = centerElevation;
    output.slopeMagnitude = length(float2(slopeEast, slopeSouth));
    output.normalChartUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));
    output.curvatureNormalized =
        clamp((centerElevation - 0.25 * (eastElevation + westElevation + southElevation + northElevation)) / stepMeters,
              -1.0, 1.0);
    return output;
}

LiveMesoPhysicalMasksSample sampleLiveMesoPhysicalMasks(Sampler2DArray primaryMasksArray,
                                                        Sampler2DArray secondaryMasksArray,
                                                        Sampler2DArray tertiaryMasksArray,
                                                        MesoTilePoolUniforms poolUniforms,
                                                        float2 chartPositionMeters) {
    LiveMesoPhysicalMasksSample output;
    output.blendWeight = 0.0;
    output.primaryMasks = float4(0.0, 0.0, 0.0, 0.0);
    output.secondaryMasks = float4(0.0, 0.0, 0.0, 0.5);
    output.tertiaryMasks = float4(0.0, 0.0, 0.0, 0.0);

    const LiveMesoPoolQuadrantWeights weights = evaluateLiveMesoPoolQuadrantWeights(poolUniforms, chartPositionMeters);
    if (weights.blendWeight <= 1.0e-5) {
        return output;
    }

    const uint maskDimension = max(poolUniforms.poolFlagsAndDimensions.w, 2u);
    float4 primarySum = float4(0.0, 0.0, 0.0, 0.0);
    float4 secondarySum = float4(0.0, 0.0, 0.0, 0.0);
    float4 tertiarySum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (uint quadrantIndex = 0u; quadrantIndex < 4u; ++quadrantIndex) {
        const float weight = resolveQuadrantWeight(weights.normalizedWeights, quadrantIndex);
        if (weight > 1.0e-5) {
            const float2 textureCoordinate = computeLiveMesoQuadrantTexelAlignedTextureCoordinate(
                poolUniforms, chartPositionMeters, quadrantIndex, maskDimension);
            const uint layerIndex = resolveQuadrantLayerIndex(poolUniforms.quadrantLayerIndices, quadrantIndex);
            const float3 sampleCoordinate = float3(textureCoordinate, float(layerIndex));
            primarySum += primaryMasksArray.SampleLevel(sampleCoordinate, 0.0) * weight;
            secondarySum += secondaryMasksArray.SampleLevel(sampleCoordinate, 0.0) * weight;
            tertiarySum += tertiaryMasksArray.SampleLevel(sampleCoordinate, 0.0) * weight;
        }
    }

    output.blendWeight = weights.blendWeight;
    output.primaryMasks = primarySum;
    output.secondaryMasks = secondarySum;
    output.tertiaryMasks = tertiarySum;
    return output;
}

// Sentinel-safe manual 4-tap bilinear sampling over nearest-sampled water layers so dry -1e5 sentinels never bleed
// across shoreline texels into wet water elevations.
float sampleLiveMesoWaterSurfaceMeters(Sampler2DArray waterArray, MesoTilePoolUniforms poolUniforms,
                                       float2 chartPositionMeters, out bool hasValidWaterOut) {
    hasValidWaterOut = false;
    const LiveMesoPoolQuadrantWeights weights = evaluateLiveMesoPoolQuadrantWeights(poolUniforms, chartPositionMeters);
    if (weights.blendWeight <= 1.0e-5) { return 0.0; }

    const uint maskDimension = max(poolUniforms.poolFlagsAndDimensions.w, 2u);
    const float dimensionFloat = float(maskDimension);
    const float maximumTexelFloat = dimensionFloat - 1.0;
    const float inverseDimension = 1.0 / dimensionFloat;
    const float halfInnerSpan = 0.5 * poolUniforms.splitOriginAndSpans.z;
    const float totalSpanMeters = max(poolUniforms.splitOriginAndSpans.w, 1.0);
    float waterSum = 0.0;
    float validWeightSum = 0.0;
    [unroll]
    for (uint quadrantIndex = 0u; quadrantIndex < 4u; ++quadrantIndex) {
        const float weight = resolveQuadrantWeight(weights.normalizedWeights, quadrantIndex);
        if (weight <= 1.0e-5) { continue; }
        const float signEast = ((quadrantIndex & 1u) != 0u) ? 1.0 : -1.0;
        const float signSouth = ((quadrantIndex & 2u) != 0u) ? 1.0 : -1.0;
        const float2 quadrantCenter = poolUniforms.splitOriginAndSpans.xy + float2(signEast, signSouth) * halfInnerSpan;
        const float2 normalized = saturate((chartPositionMeters - quadrantCenter) / totalSpanMeters + float2(0.5, 0.5));
        const float2 continuousTexel = normalized * maximumTexelFloat;
        const int2 baseTexel = int2(floor(continuousTexel));
        const float2 texelFraction = continuousTexel - float2(baseTexel);
        const int maximumTexelIndex = int(maskDimension - 1u);
        const float layerFloat = float(resolveQuadrantLayerIndex(poolUniforms.quadrantLayerIndices, quadrantIndex));
        const float tapWeights[4] = {(1.0 - texelFraction.x) * (1.0 - texelFraction.y),
                                     texelFraction.x * (1.0 - texelFraction.y),
                                     (1.0 - texelFraction.x) * texelFraction.y, texelFraction.x * texelFraction.y};
        const int2 tapOffsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};
        [unroll]
        for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
            const int2 clampedTexel = clamp(baseTexel + tapOffsets[tapIndex], int2(0, 0), int2(maximumTexelIndex, maximumTexelIndex));
            const float2 sampleTextureCoordinate = (float2(clampedTexel) + float2(0.5, 0.5)) * inverseDimension;
            const float waterSample = waterArray.SampleLevel(float3(sampleTextureCoordinate, layerFloat), 0.0).x;
            if (waterSample > liveMesoDryWaterThresholdMeters) {
                const float combinedWeight = weight * tapWeights[tapIndex];
                waterSum += waterSample * combinedWeight;
                validWeightSum += combinedWeight;
            }
        }
    }
    if (validWeightSum > 1.0e-4) {
        hasValidWaterOut = true;
        return waterSum / validWeightSum;
    }
    return 0.0;
}
