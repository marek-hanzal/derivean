// Hardware-mipmapped 8x-anisotropic triplanar PBR cache sampling, exact-endpoint crevice-first Height-Blend,
// Mikkelsen (2010, 2020) tangent-plane surface-gradient projection, and porosity-driven Lekner & Dorf (1988)
// wetness response for the Deferred Surface Shading Pass.
// References: Toksvig (2005); Mikkelsen (2010, 2020); Lekner & Dorf (1988) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"

struct TriplanarProceduralPbrSample {
    float3 relativeMineralAlbedoScale;
    float3 chartSpaceHeightGradient;
    float microHeight;
    float bakedRoughness;
    float cavityAmbientOcclusion;
};

// Samples one cached 512x512 Toksvig-mipmapped PBR layer via analytical ray-differential SampleGrad triplanar mapping
// (ZERO ddx/ddy quad bleeding or silhouette halos, 100% replay-deterministic hardware trilinear+anisotropic mipmaps),
// skipping negligible projection axes (< 0.02 weight) for minimal texture bandwidth on horizontal terrain and cliffs.
TriplanarProceduralPbrSample sampleCachedProceduralPbrTriplanar(
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray,
    float cacheLayerIndex, float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float3 materialCoordinatesMeters, float3 surfaceNormalChartUnit,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters
) {
    const float3 absoluteNormal = abs(surfaceNormalChartUnit);
    const float3 sharpWeights = pow(max(absoluteNormal, float3(1.0e-4)), float3(4.0, 4.0, 4.0));
    const float weightSum = max(sharpWeights.x + sharpWeights.y + sharpWeights.z, 1.0e-5);
    const float3 blendWeights = sharpWeights / weightSum;
    const float3 prunedWeights = max(blendWeights - float3(0.02, 0.02, 0.02), float3(0.0, 0.0, 0.0));

    const float horizontalTextureFootprint = max(horizontalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float verticalTextureFootprint = max(verticalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float isotropicTextureFootprint = max(isotropicFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float2 cliffGradientX = float2(min(horizontalTextureFootprint, isotropicTextureFootprint * 4.0), 0.0);
    const float2 cliffGradientY = float2(0.0, min(verticalTextureFootprint, isotropicTextureFootprint * 4.0));
    const float2 groundGradientX = float2(isotropicTextureFootprint, 0.0);
    const float2 groundGradientY = float2(0.0, min(horizontalTextureFootprint, isotropicTextureFootprint * 4.0));

    const float3 scaledPosition = materialCoordinatesMeters * inverseTileSpanPerMeter;

    float3 accumulatedLinearAlbedo = float3(0.0, 0.0, 0.0);
    float accumulatedHeight = 0.0;
    float accumulatedRoughness = 0.0;
    float accumulatedOcclusion = 0.0;
    float3 accumulatedChartGradient = float3(0.0, 0.0, 0.0);
    float accumulatedWeight = 0.0;

    // X-facing cliff walls (YZ plane: u = z, v = y so horizontal bedding runs vertically along chart Y).
    if (prunedWeights.x > 0.0) {
        const float2 textureCoordinatesX = scaledPosition.zy;
        const float4 albedoHeightX =
            albedoHeightArray.SampleGrad(float3(textureCoordinatesX, cacheLayerIndex), cliffGradientX, cliffGradientY);
        const float4 normalRoughnessOcclusionX = normalRoughnessOcclusionArray.SampleGrad(
            float3(textureCoordinatesX, cacheLayerIndex), cliffGradientX, cliffGradientY);
        const float3 tangentNormalX = decodeProceduralPbrTangentNormal(normalRoughnessOcclusionX.rg);
        const float2 slopeTextureX = -(tangentNormalX.xy / max(tangentNormalX.z, 0.25));
        accumulatedLinearAlbedo += (albedoHeightX.rgb * albedoHeightX.rgb) * prunedWeights.x;
        accumulatedHeight += albedoHeightX.a * prunedWeights.x;
        accumulatedRoughness += normalRoughnessOcclusionX.b * prunedWeights.x;
        accumulatedOcclusion += normalRoughnessOcclusionX.a * prunedWeights.x;
        accumulatedChartGradient += float3(0.0, slopeTextureX.y, slopeTextureX.x) * prunedWeights.x;
        accumulatedWeight += prunedWeights.x;
    }

    // Y-facing ground/plateau surfaces (XZ plane: u = x, v = z).
    if (prunedWeights.y > 0.0) {
        const float2 textureCoordinatesY = scaledPosition.xz;
        const float4 albedoHeightY = albedoHeightArray.SampleGrad(
            float3(textureCoordinatesY, cacheLayerIndex), groundGradientX, groundGradientY);
        const float4 normalRoughnessOcclusionY = normalRoughnessOcclusionArray.SampleGrad(
            float3(textureCoordinatesY, cacheLayerIndex), groundGradientX, groundGradientY);
        const float3 tangentNormalY = decodeProceduralPbrTangentNormal(normalRoughnessOcclusionY.rg);
        const float2 slopeTextureY = -(tangentNormalY.xy / max(tangentNormalY.z, 0.25));
        accumulatedLinearAlbedo += (albedoHeightY.rgb * albedoHeightY.rgb) * prunedWeights.y;
        accumulatedHeight += albedoHeightY.a * prunedWeights.y;
        accumulatedRoughness += normalRoughnessOcclusionY.b * prunedWeights.y;
        // Horizontal sedimentary bedding ledges and fracture undercuts express full depth on steep walls (X/Z);
        // flat horizontal caps expose weathered bedding planes with gentler crevice darkening and slope.
        accumulatedOcclusion += lerp(1.0, normalRoughnessOcclusionY.a, 0.45) * prunedWeights.y;
        accumulatedChartGradient += float3(slopeTextureY.x, 0.0, slopeTextureY.y) * (0.72 * prunedWeights.y);
        accumulatedWeight += prunedWeights.y;
    }

    // Z-facing cliff walls (XY plane: u = x, v = y so horizontal bedding runs vertically along chart Y).
    if (prunedWeights.z > 0.0) {
        const float2 textureCoordinatesZ = scaledPosition.xy;
        const float4 albedoHeightZ =
            albedoHeightArray.SampleGrad(float3(textureCoordinatesZ, cacheLayerIndex), cliffGradientX, cliffGradientY);
        const float4 normalRoughnessOcclusionZ = normalRoughnessOcclusionArray.SampleGrad(
            float3(textureCoordinatesZ, cacheLayerIndex), cliffGradientX, cliffGradientY);
        const float3 tangentNormalZ = decodeProceduralPbrTangentNormal(normalRoughnessOcclusionZ.rg);
        const float2 slopeTextureZ = -(tangentNormalZ.xy / max(tangentNormalZ.z, 0.25));
        accumulatedLinearAlbedo += (albedoHeightZ.rgb * albedoHeightZ.rgb) * prunedWeights.z;
        accumulatedHeight += albedoHeightZ.a * prunedWeights.z;
        accumulatedRoughness += normalRoughnessOcclusionZ.b * prunedWeights.z;
        accumulatedOcclusion += normalRoughnessOcclusionZ.a * prunedWeights.z;
        accumulatedChartGradient += float3(slopeTextureZ.x, slopeTextureZ.y, 0.0) * prunedWeights.z;
        accumulatedWeight += prunedWeights.z;
    }

    const float inverseWeight = 1.0 / max(accumulatedWeight, 1.0e-4);
    const float3 bakedLinearAlbedo = accumulatedLinearAlbedo * inverseWeight;
    const float3 safeReferenceTint = max(mineralogyReferenceTint, float3(0.025, 0.025, 0.025));
    const float3 rawRelativeScale = clamp(bakedLinearAlbedo / safeReferenceTint, float3(0.78), float3(1.24));
    const float contrastBlend = saturate(albedoContrastAmplitude * 4.2);

    TriplanarProceduralPbrSample result;
    result.relativeMineralAlbedoScale = lerp(float3(1.0, 1.0, 1.0), rawRelativeScale, contrastBlend);
    result.chartSpaceHeightGradient = accumulatedChartGradient * (inverseWeight * (0.22 + 0.78 * reliefAmplitude));
    result.microHeight = saturate(accumulatedHeight * inverseWeight);
    result.bakedRoughness = clamp(accumulatedRoughness * inverseWeight, 0.08, 0.98);
    result.cavityAmbientOcclusion = clamp(accumulatedOcclusion * inverseWeight, 0.45, 1.0);
    return result;
}

// Crevice-first exact-endpoint Height-Blend: secondary matter (sand, moss, soil, snow) settles into primary rock
// micro-crevices first while raised primary ridges poke sharply through, with exact 0.0 and 1.0 endpoint conservation.
float computeHeightBlendSecondaryWeight(float primaryHeight, float secondaryHeight, float linearSecondaryBlend,
                                        float heightBlendContrast) {
    const float clampedBlend = saturate(linearSecondaryBlend);
    if (clampedBlend <= 1.0e-4) {
        return 0.0;
    }
    if (clampedBlend >= 1.0 - 1.0e-4) {
        return 1.0;
    }
    const float width = clamp(heightBlendContrast, 0.04, 0.45);
    const float primaryScore = (1.0 - clampedBlend) * (1.0 + primaryHeight);
    const float secondaryScore = clampedBlend * (1.0 + secondaryHeight);
    const float floorThreshold = max(primaryScore, secondaryScore) - width;
    const float primaryWeight = max(primaryScore - floorThreshold, 0.0);
    const float secondaryWeight = max(secondaryScore - floorThreshold, 0.0);
    return secondaryWeight / max(primaryWeight + secondaryWeight, 1.0e-5);
}

// Physically based porosity-driven wetness modulation (Lekner & Dorf 1988): darkens porous diffuse surfaces strongly
// while pooling glossy water films in recessed micro-height cavities first and smoothing micro-normals.
void applyPorosityDrivenSurfaceWetness(
    float runtimeWetness, float bakedMoistureFraction, float porosity, float microHeight, float organicVelvetFraction,
    float snowIceCover, float slopeGradient, inout float3 linearAlbedoRgbInOut, inout float perceptualRoughnessInOut,
    out float effectiveFilmWetnessOut, out float wetNormalFlatteningOut
) {
    effectiveFilmWetnessOut = 0.0;
    wetNormalFlatteningOut = 1.0;
    const float dryGroundWetness = saturate(runtimeWetness) * (1.0 - saturate(snowIceCover));
    if (dryGroundWetness <= 0.04) {
        return;
    }
    const float microBasinMask = 1.0 - smoothstep(0.18, 0.68, saturate(microHeight));
    const float incrementalWetness = saturate(dryGroundWetness - bakedMoistureFraction * 0.70);
    const float3 leknerWetAlbedo =
        (linearAlbedoRgbInOut * (0.97963 * 0.529)) /
        max(float3(1.0, 1.0, 1.0) - 0.471 * linearAlbedoRgbInOut, float3(0.25, 0.25, 0.25));
    const float porousDarkenStrength =
        saturate(incrementalWetness * (0.24 + 0.76 * saturate(porosity)) * (0.78 + 0.22 * microBasinMask)) *
        (1.0 - 0.42 * saturate(organicVelvetFraction));
    linearAlbedoRgbInOut = lerp(linearAlbedoRgbInOut, leknerWetAlbedo, porousDarkenStrength);

    const float dampBlend = smoothstep(0.06, 0.68, dryGroundWetness);
    // Wetness lowers rough mineral surfaces smoothly and must never roughen already-glossy wet rock or puddles.
    const float targetDampMineralRoughness =
        min(perceptualRoughnessInOut, lerp(0.44, 0.28, saturate(porosity)));
    const float dampMineralRoughness = lerp(perceptualRoughnessInOut, targetDampMineralRoughness, dampBlend);
    const float dampOrganicRoughness =
        lerp(perceptualRoughnessInOut, max(perceptualRoughnessInOut * 0.85, 0.72), dampBlend);
    const float dampCrestRoughness = lerp(dampMineralRoughness, dampOrganicRoughness, saturate(organicVelvetFraction));
    const float localBasinWetness = saturate(dryGroundWetness + 0.28 * microBasinMask - 0.14);
    const float poolingFilm = smoothstep(0.36, 0.82, localBasinWetness) *
                              (1.0 - smoothstep(0.18, 0.48, slopeGradient)) *
                              (1.0 - 0.90 * saturate(organicVelvetFraction));
    perceptualRoughnessInOut = clamp(min(dampCrestRoughness, lerp(dampCrestRoughness, 0.12, poolingFilm)), 0.10, 0.97);
    effectiveFilmWetnessOut =
        lerp(smoothstep(0.08, 0.30, dryGroundWetness) * dryGroundWetness * 0.40, 1.0, poolingFilm) *
        (1.0 - 0.85 * saturate(organicVelvetFraction));
    wetNormalFlatteningOut = 1.0 - 0.88 * poolingFilm;
}
