// Modular GPU compute PBR tile synthesizer (<= 200 lines): synthesizes seamless 512x512 Mip 0 plus groupshared
// Toksvig Mip 1 (256x256) and Mip 2 (128x128) and exports Mip 2 to scratch for Passes 2..3 down to 1x1.
// Zero material-class conditionals: crystalline mineral mosaics, stepped geological strata, angular planar cleavage,
// packed cobbles/angular clasts, polygonal desiccation cracks, vesicular pores, organic crumbs, and asymmetric
// wind ripples emerge smoothly from continuous MaterialSurfaceRecipe parameters with restrained micro-relief.
// References: Perlin (2002); Worley (1996); Toksvig (2005); Lekner & Dorf (1988); Quilez (2013) (docs/credits.md).
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "procedural-pbr-cache/ProceduralPbrStrataAndClastGenerators.slang"

#ifdef DERIVEAN_DXIL
RWTexture2DArray<float4> albedoHeightMip0Output : register(u0, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionMip0Output : register(u1, space1);
RWTexture2DArray<float4> albedoHeightMip1Output : register(u2, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionMip1Output : register(u3, space1);
RWTexture2DArray<float4> albedoHeightMip2Output : register(u4, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionMip2Output : register(u5, space1);
RWStructuredBuffer<ProceduralPbrScratchTexel> mipTwoScratchBuffer : register(u6, space1);
ConstantBuffer<ProceduralPbrBakeUniforms> bakeUniforms : register(b0, space2);
#else
ConstantBuffer<ProceduralPbrBakeUniforms> bakeUniforms;
RWStructuredBuffer<ProceduralPbrScratchTexel> mipTwoScratchBuffer;
RWTexture2DArray<float4> albedoHeightMip0Output;
RWTexture2DArray<float4> normalRoughnessOcclusionMip0Output;
RWTexture2DArray<float4> albedoHeightMip1Output;
RWTexture2DArray<float4> normalRoughnessOcclusionMip1Output;
RWTexture2DArray<float4> albedoHeightMip2Output;
RWTexture2DArray<float4> normalRoughnessOcclusionMip2Output;
#endif

groupshared ProceduralPbrScratchTexel sharedMip0Texels[8][8];
groupshared ProceduralPbrScratchTexel sharedMip1Texels[4][4];

ProceduralPbrScratchTexel synthesizeProceduralPbrSurfaceTexel(float2 unitTextureCoordinates,
                                                              ProceduralPbrBakeUniforms uniforms) {
    const float grainSizeMeters = clamp(uniforms.grainBeddingFractureRoughness.x, 0.002, 2.0);
    const float beddingFrequencyPerMeter = clamp(uniforms.grainBeddingFractureRoughness.y, 0.0, 4.0);
    const float fractureDensity = saturate(uniforms.grainBeddingFractureRoughness.z);
    const float surfaceRoughnessBase = clamp(uniforms.grainBeddingFractureRoughness.w, 0.08, 0.96);

    const float porosity = saturate(uniforms.porosityWeatheringOrganicDrift.x);
    const float weatheringAge = saturate(uniforms.porosityWeatheringOrganicDrift.y);
    const float organicLitterFraction = saturate(uniforms.porosityWeatheringOrganicDrift.z);
    const float directionalDriftStrength = saturate(uniforms.porosityWeatheringOrganicDrift.w);

    const float3 mineralogyTint = clamp(uniforms.mineralogyTintAndRelief.rgb, float3(0.01), float3(0.96));
    const float reliefAmplitude = clamp(uniforms.mineralogyTintAndRelief.w, 0.05, 1.0);
    const float albedoContrastAmplitude = clamp(uniforms.contrastSpanMoistureSparkle.x, 0.02, 0.35);
    const float tileWorldSpanMeters = clamp(uniforms.contrastSpanMoistureSparkle.y, 0.5, 16.0);
    const float moistureFraction = saturate(uniforms.contrastSpanMoistureSparkle.z);

    const float crystallineMosaicStrength = saturate(uniforms.microstructureGeneratorWeights.x);
    const float clastPackingStrength = saturate(uniforms.microstructureGeneratorWeights.y);
    const float polygonalShrinkageStrength = saturate(uniforms.microstructureGeneratorWeights.z);
    const float vesicularPoreStrength = saturate(uniforms.microstructureGeneratorWeights.w);
    const uint seed = uniforms.seedAndDimensions.x;

    // 1. High-frequency band-limited periodic mineral base fBm (8..64 cycles/tile) in dimensionless tangent-slope
    // units: minimal broad slope prevents puffy pillow waves while fine/grain octaves provide crisp stone texture.
    const float3 octaveBroad =
        evaluatePeriodicGradientNoiseTwoDimensional(unitTextureCoordinates, uint2(8u, 8u), seed + 101u);
    const float3 octaveMedium =
        evaluatePeriodicGradientNoiseTwoDimensional(unitTextureCoordinates, uint2(16u, 16u), seed + 211u);
    const float2 warpedTextureCoordinates = unitTextureCoordinates + float2(octaveBroad.x, octaveMedium.x) * 0.011;
    const float3 octaveFine =
        evaluatePeriodicGradientNoiseTwoDimensional(warpedTextureCoordinates, uint2(32u, 32u), seed + 317u);
    const float3 octaveGrain =
        evaluatePeriodicGradientNoiseTwoDimensional(warpedTextureCoordinates, uint2(64u, 64u), seed + 449u);

    const float grainLogNormalized = saturate((log2(grainSizeMeters) + 9.0) * 0.10);
    const float broadWeight = lerp(0.05, 0.14, grainLogNormalized);
    const float mediumWeight = lerp(0.18, 0.26, grainLogNormalized);
    const float fineWeight = lerp(0.44, 0.36, grainLogNormalized);
    const float grainWeight = lerp(0.33, 0.24, grainLogNormalized);

    ProceduralPbrSynthesisAccumulator accumulator;
    accumulator.heightScalar = 0.50 + (octaveBroad.x * broadWeight + octaveMedium.x * mediumWeight +
                                       octaveFine.x * fineWeight + octaveGrain.x * grainWeight) *
                                          0.15;
    accumulator.heightTextureGradient =
        (octaveBroad.yz * (broadWeight * (0.04 / 8.0)) + octaveMedium.yz * (mediumWeight * (0.14 / 16.0)) +
         octaveFine.yz * (fineWeight * (0.24 / 32.0)) + octaveGrain.yz * (grainWeight * (0.18 / 64.0))) *
        lerp(1.0, 0.72, weatheringAge);
    accumulator.cavityAmbientOcclusion = 1.0;
    accumulator.mineralToneSignal =
        octaveBroad.x * 0.10 + octaveMedium.x * 0.22 + octaveFine.x * 0.36 + octaveGrain.x * 0.28;
    accumulator.mineralChromaticBias = (octaveMedium.x * 0.45 - octaveFine.x * 0.25) * 0.25;
    accumulator.organicTuftZeroMean = 0.0;
    accumulator.roughnessOffset = 0.0;

    // 2. Modular physical microstructure generators (100% continuous data-driven, zero class branches).
    accumulateCrystallineMineralMosaic(
        warpedTextureCoordinates, crystallineMosaicStrength, grainSizeMeters, beddingFrequencyPerMeter, weatheringAge,
        tileWorldSpanMeters, seed, accumulator);
    float beddingColorShift = 0.0;
    accumulateGeologicalStrataAndFractures(
        unitTextureCoordinates, octaveBroad, octaveMedium, beddingFrequencyPerMeter, fractureDensity, weatheringAge,
        clastPackingStrength, polygonalShrinkageStrength, organicLitterFraction, tileWorldSpanMeters, seed,
        accumulator, beddingColorShift);
    accumulatePackedClastsAndPolygonalCracks(
        unitTextureCoordinates, warpedTextureCoordinates, octaveBroad, octaveMedium, clastPackingStrength,
        polygonalShrinkageStrength, directionalDriftStrength, fractureDensity, weatheringAge, grainSizeMeters,
        tileWorldSpanMeters, seed, accumulator);
    accumulateVesicularPoresAndOrganicCrumbs(
        unitTextureCoordinates, warpedTextureCoordinates, octaveFine, octaveGrain, vesicularPoreStrength, porosity,
        organicLitterFraction, directionalDriftStrength, seed, accumulator);

    // 3. Finalize linear albedo, matte/crystalline perceptual roughness, physically restrained normal, and cavity AO.
    const float clampedHeight = saturate(accumulator.heightScalar);
    const float clampedOcclusion = clamp(accumulator.cavityAmbientOcclusion, 0.42, 1.0);
    const float chromaShift = clamp(accumulator.mineralChromaticBias, -0.75, 0.75) * albedoContrastAmplitude;
    const float toneSignal = clamp(accumulator.mineralToneSignal, -1.35, 1.35);
    // Neutral mineral luminance contrast + subtle geological hue variation (zero artificial blue/orange Jupiter bands
    // on grey gneiss, dark anthracite coal, or steel hematite; warm ochre tint comes from mineralogyTint naturally).
    const float3 mineralChromaticScale = float3(
        1.0 + (toneSignal * 0.96 + beddingColorShift * 0.88) * albedoContrastAmplitude + chromaShift * 0.24,
        1.0 + (toneSignal * 0.96 + beddingColorShift * 0.82) * albedoContrastAmplitude + chromaShift * 0.04,
        1.0 + (toneSignal * 0.96 + beddingColorShift * 0.72) * albedoContrastAmplitude - chromaShift * 0.22);
    const float3 organicChromaticScale = float3(
        1.0 + accumulator.organicTuftZeroMean * 0.34,
        1.0 + accumulator.organicTuftZeroMean * 0.46,
        1.0 + accumulator.organicTuftZeroMean * 0.22);
    const float3 combinedChromaticScale =
        clamp(mineralChromaticScale * organicChromaticScale, float3(0.58), float3(1.44));
    float3 linearAlbedo = clamp(mineralogyTint * combinedChromaticScale, float3(0.008), float3(0.96));

    // Preserve authentic matte roughness on dry rock/soil/sand while allowing crisp crystal/ore micro-variation.
    const float matteFloor = surfaceRoughnessBase >= 0.78 ? max(surfaceRoughnessBase - 0.05, 0.76) : 0.12;
    float perceptualRoughness = clamp(
        surfaceRoughnessBase + (0.5 - clampedHeight) * 0.08 + accumulator.roughnessOffset + weatheringAge * 0.02,
        matteFloor, 0.98);

    // Baked regional moisture modulation (Lekner & Dorf 1988 porosity-weighted internal reflection darkening).
    float normalSlopeScale = lerp(0.35, 1.05, reliefAmplitude);
    if (moistureFraction > 0.01) {
        const float microBasinMask = 1.0 - smoothstep(0.18, 0.68, clampedHeight);
        const float3 leknerWetAlbedo =
            (linearAlbedo * (0.97963 * 0.529)) / max(float3(1.0) - 0.471 * linearAlbedo, float3(0.25));
        const float porousDarkenWeight =
            saturate(moistureFraction * (0.28 + 0.72 * porosity) * (0.75 + 0.25 * microBasinMask)) *
            (1.0 - 0.40 * organicLitterFraction);
        linearAlbedo = lerp(linearAlbedo, leknerWetAlbedo, porousDarkenWeight);

        const float localPool =
            saturate(moistureFraction * (0.55 + 0.45 * microBasinMask)) * (1.0 - 0.75 * organicLitterFraction);
        perceptualRoughness = lerp(perceptualRoughness, lerp(0.40, 0.14, localPool), localPool);
        normalSlopeScale *= lerp(1.0, 0.55, localPool);
    }

    // Restrained tangent-slope ceiling (<= 0.54 -> <= 28.4 deg) keeps planar rock cleavage crisp while eliminating
    // melted pillow shadows and grazing black edges.
    const float2 scaledGradient =
        clamp(accumulator.heightTextureGradient * normalSlopeScale, float2(-0.54, -0.54), float2(0.54, 0.54));
    const float3 unitTangentNormal = normalize(float3(-scaledGradient.x, -scaledGradient.y, 1.0));

    ProceduralPbrScratchTexel outputTexel;
    outputTexel.albedoHeight = float4(sqrt(saturate(linearAlbedo)), clampedHeight);
    outputTexel.normalRoughnessOcclusion = float4(
        encodeProceduralPbrTangentNormal(unitTangentNormal), perceptualRoughness, clampedOcclusion);
    return outputTexel;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint tileResolution = max(bakeUniforms.seedAndDimensions.y, 1u);
    const uint mipTwoExtent = max(bakeUniforms.seedAndDimensions.z, 1u);
    const uint localX = groupThreadIdentifier.x;
    const uint localY = groupThreadIdentifier.y;

    const float2 unitTextureCoordinates = (float2(dispatchThreadIdentifier.xy) + 0.5) / float(tileResolution);
    const ProceduralPbrScratchTexel mip0Texel =
        synthesizeProceduralPbrSurfaceTexel(unitTextureCoordinates, bakeUniforms);
    sharedMip0Texels[localY][localX] = mip0Texel;

    albedoHeightMip0Output[uint3(dispatchThreadIdentifier.xy, 0u)] = mip0Texel.albedoHeight;
    normalRoughnessOcclusionMip0Output[uint3(dispatchThreadIdentifier.xy, 0u)] = mip0Texel.normalRoughnessOcclusion;
    GroupMemoryBarrierWithGroupSync();

    if (localX < 4u && localY < 4u) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const ProceduralPbrScratchTexel mip1Texel = reduceFourProceduralPbrTexelsToksvig(
            sharedMip0Texels[sourceY][sourceX], sharedMip0Texels[sourceY][sourceX + 1u],
            sharedMip0Texels[sourceY + 1u][sourceX], sharedMip0Texels[sourceY + 1u][sourceX + 1u]);
        sharedMip1Texels[localY][localX] = mip1Texel;
        const uint2 mip1Coordinates = groupIdentifier.xy * 4u + uint2(localX, localY);
        albedoHeightMip1Output[uint3(mip1Coordinates, 0u)] = mip1Texel.albedoHeight;
        normalRoughnessOcclusionMip1Output[uint3(mip1Coordinates, 0u)] = mip1Texel.normalRoughnessOcclusion;
    }
    GroupMemoryBarrierWithGroupSync();

    if (localX < 2u && localY < 2u) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const ProceduralPbrScratchTexel mip2Texel = reduceFourProceduralPbrTexelsToksvig(
            sharedMip1Texels[sourceY][sourceX], sharedMip1Texels[sourceY][sourceX + 1u],
            sharedMip1Texels[sourceY + 1u][sourceX], sharedMip1Texels[sourceY + 1u][sourceX + 1u]);
        const uint2 mip2Coordinates = groupIdentifier.xy * 2u + uint2(localX, localY);
        albedoHeightMip2Output[uint3(mip2Coordinates, 0u)] = mip2Texel.albedoHeight;
        normalRoughnessOcclusionMip2Output[uint3(mip2Coordinates, 0u)] = mip2Texel.normalRoughnessOcclusion;
        mipTwoScratchBuffer[mip2Coordinates.y * mipTwoExtent + mip2Coordinates.x] = mip2Texel;
    }
}
