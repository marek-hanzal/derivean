// Shared std140 procedural PBR cache uniforms, scratch texel layout, and Toksvig (2005) variance-preserving
// 2x2 normal-to-roughness mip reduction used by both BakeProceduralPbrSurfaceTile and DownsampleProceduralPbrMips.
// References: Toksvig (2005) (docs/credits.md).
#pragma once

static const uint proceduralPbrUniformRowCapacity = 32u;
static const uint proceduralPbrMatterClassCount = 28u;

// Matches C++ ProceduralPbrBakeUniforms (96 bytes, 6 x 16B std140).
struct ProceduralPbrBakeUniforms {
    // x = grainSizeMeters, y = beddingFrequencyPerMeter, z = fractureDensity, w = surfaceRoughnessBase.
    float4 grainBeddingFractureRoughness;
    // x = porosity, y = weatheringAge, z = organicLitterFraction, w = directionalDriftStrength.
    float4 porosityWeatheringOrganicDrift;
    // xyz = mineralogyTint (linear RGB), w = reliefAmplitude.
    float4 mineralogyTintAndRelief;
    // x = albedoContrastAmplitude, y = tileWorldSpanMeters, z = moistureFraction, w = crystalSparkleStrength.
    float4 contrastSpanMoistureSparkle;
    // x = crystallineMosaicStrength, y = clastPackingStrength, z = polygonalShrinkageStrength, w = vesicularPoreStrength.
    float4 microstructureGeneratorWeights;
    // x = patternSeed, y = tileResolution, z = mipTwoExtent, w = reserved.
    uint4 seedAndDimensions;
};

// Matches C++ ProceduralPbrDownsampleUniforms (32 bytes, std140).
struct ProceduralPbrDownsampleUniforms {
    // x = sourceExtent, y = mipLevelsToEmit (1..4), z = writeNextScratchFlag, w = reserved.
    uint4 sourceExtentAndOptions;
    // x = firstDestinationExtent, y = secondDestinationExtent, z = thirdDestinationExtent, w = fourthDestinationExtent.
    uint4 destinationExtents;
};

// Matches C++ ProceduralPbrCacheUniforms (2080 bytes, std140) bound at fragment uniform slot 3.
struct ProceduralPbrCacheUniforms {
    // x = activeFlag, y = slotCapacity, z = tileResolution, w = mipLevelCount.
    uint4 cacheStatusAndCounts;
    // x = cacheLayerIndex (<0 invalid), y = inverseTileSpanPerMeter, z = porosity, w = reliefAmplitude.
    float4 matterClassSlotAndScale[proceduralPbrUniformRowCapacity];
    // x = albedoContrastAmplitude, y = heightBlendContrast, z = velvetScatterWeight, w = crystalSparkleStrength.
    float4 matterClassOpticalModulation[proceduralPbrUniformRowCapacity];
    // xyz = mineralogyReferenceTint (linear RGB), w = surfaceRoughnessBase.
    float4 matterClassMineralogyReferenceTint[proceduralPbrUniformRowCapacity];
    // x = beddingOrientationStrength, y = fineDetailFrequencyScale, z = horizontalReliefRetention, w = stochasticBlendContrast.
    float4 matterClassSamplingControls[proceduralPbrUniformRowCapacity];
    // x = regionalBakedMoistureFraction, yzw = reserved.
    float4 regionalMoistureAndReserved;
};

// 32-byte packed texel exchanged between mip-chain compute passes without same-texture read/write aliasing.
struct ProceduralPbrScratchTexel {
    // rgb = gamma-2 encoded linear albedo, a = normalized micro-relief height [0..1].
    float4 albedoHeight;
    // rg = packed tangent normal XY (0.5 + 0.5 * normal.xy), b = perceptual roughness, a = micro-AO.
    float4 normalRoughnessOcclusion;
};

float3 decodeProceduralPbrTangentNormal(float2 packedNormalXy) {
    const float2 signedNormalXy = clamp(packedNormalXy * 2.0 - 1.0, float2(-0.995, -0.995), float2(0.995, 0.995));
    const float normalZ = sqrt(max(1.0 - dot(signedNormalXy, signedNormalXy), 1.0e-4));
    return float3(signedNormalXy, normalZ);
}

half3 decodeProceduralPbrTangentNormalHalf(half2 packedNormalXy) {
    const half2 signedNormalXy =
        clamp(packedNormalXy * half(2.0h) - half2(1.0h, 1.0h), half2(-0.995h, -0.995h), half2(0.995h, 0.995h));
    const half normalZ = sqrt(max(half(1.0h) - dot(signedNormalXy, signedNormalXy), half(1.0e-3h)));
    return half3(signedNormalXy, normalZ);
}

float2 encodeProceduralPbrTangentNormal(float3 unitTangentNormal) {
    return saturate(unitTangentNormal.xy * 0.5 + 0.5);
}

// Variance-preserving Toksvig (2005) 2x2 texel reduction: averages linear albedo, height, and cavity AO while folding
// sub-texel normal dispersion into microfacet perceptual roughness to eliminate distant specular aliasing and moire.
ProceduralPbrScratchTexel reduceFourProceduralPbrTexelsToksvig(
    ProceduralPbrScratchTexel texel00, ProceduralPbrScratchTexel texel10,
    ProceduralPbrScratchTexel texel01, ProceduralPbrScratchTexel texel11
) {
    const float3 linearAlbedo = 0.25 * (
        texel00.albedoHeight.rgb * texel00.albedoHeight.rgb +
        texel10.albedoHeight.rgb * texel10.albedoHeight.rgb +
        texel01.albedoHeight.rgb * texel01.albedoHeight.rgb +
        texel11.albedoHeight.rgb * texel11.albedoHeight.rgb);
    const float averageHeight = 0.25 * (
        texel00.albedoHeight.a + texel10.albedoHeight.a + texel01.albedoHeight.a + texel11.albedoHeight.a);

    const float3 normal00 = decodeProceduralPbrTangentNormal(texel00.normalRoughnessOcclusion.rg);
    const float3 normal10 = decodeProceduralPbrTangentNormal(texel10.normalRoughnessOcclusion.rg);
    const float3 normal01 = decodeProceduralPbrTangentNormal(texel01.normalRoughnessOcclusion.rg);
    const float3 normal11 = decodeProceduralPbrTangentNormal(texel11.normalRoughnessOcclusion.rg);
    const float3 meanNormal = 0.25 * (normal00 + normal10 + normal01 + normal11);
    const float meanNormalLength = clamp(length(meanNormal), 1.0e-4, 1.0);
    const float3 unitMeanNormal = meanNormal / meanNormalLength;

    const float roughness00 = texel00.normalRoughnessOcclusion.b;
    const float roughness10 = texel10.normalRoughnessOcclusion.b;
    const float roughness01 = texel01.normalRoughnessOcclusion.b;
    const float roughness11 = texel11.normalRoughnessOcclusion.b;
    const float meanRoughnessSquared = 0.25 * (
        roughness00 * roughness00 + roughness10 * roughness10 +
        roughness01 * roughness01 + roughness11 * roughness11);
    // Exact Toksvig (2005) slope variance: for unit normals n_z ~ 1 - 0.5*(sx^2 + sy^2), Var(s) = 2*(1 - |n|) / |n|.
    const float toksvigVariance = clamp(2.0 * (1.0 - meanNormalLength) / max(meanNormalLength, 0.05), 0.0, 0.50);
    const float filteredRoughness = clamp(sqrt(meanRoughnessSquared + toksvigVariance), 0.08, 0.98);

    const float averageOcclusion = 0.25 * (
        texel00.normalRoughnessOcclusion.a + texel10.normalRoughnessOcclusion.a +
        texel01.normalRoughnessOcclusion.a + texel11.normalRoughnessOcclusion.a);

    ProceduralPbrScratchTexel reduced;
    reduced.albedoHeight = float4(sqrt(saturate(linearAlbedo)), saturate(averageHeight));
    reduced.normalRoughnessOcclusion = float4(
        encodeProceduralPbrTangentNormal(unitMeanNormal), filteredRoughness, saturate(averageOcclusion));
    return reduced;
}
