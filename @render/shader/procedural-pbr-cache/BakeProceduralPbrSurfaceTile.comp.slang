// Cohesive GPU compute PBR tile synthesizer (300 lines): synthesizes seamless 512x512 Mip 0 plus groupshared Toksvig
// Mip 1 (256x256) and Mip 2 (128x128) and exports Mip 2 to scratch for Passes 2..3 down to 1x1.
// Zero material-class conditionals: every mineral grain, anisotropic strata/gravity micro-streak, stratified bed,
// cleavage fracture, wind drift, micro-pore, organic litter cushion, and moisture response emerges smoothly from
// MaterialSurfaceRecipe physical parameters.
// References: Perlin (2002); Worley (1996); Toksvig (2005); Lekner & Dorf (1988); Quilez (2013) (docs/credits.md).
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "procedural-pbr-cache/ProceduralPbrPeriodicPrimitives.slang"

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
    const uint seed = uniforms.seedAndDimensions.x;

    // 1. Fast power-of-two periodic mineral fBm (4 octaves with gentle periodic domain warp + anisotropic fine grain).
    const float3 octaveCoarse =
        evaluatePeriodicGradientNoiseTwoDimensional(unitTextureCoordinates, uint2(4u, 4u), seed + 101u);
    const float3 octaveMedium =
        evaluatePeriodicGradientNoiseTwoDimensional(unitTextureCoordinates, uint2(8u, 8u), seed + 211u);
    const float2 warpedTextureCoordinates = unitTextureCoordinates + float2(octaveCoarse.x, octaveMedium.x) * 0.028;
    const float3 octaveFine =
        evaluatePeriodicGradientNoiseTwoDimensional(warpedTextureCoordinates, uint2(16u, 16u), seed + 317u);
    const float3 octaveMicro =
        evaluatePeriodicGradientNoiseTwoDimensional(unitTextureCoordinates, uint2(32u, 32u), seed + 449u);

    // Anisotropic directional micro-grain: smoothly crossfades fine laminations along geological bedding (8x32) and
    // gravity-aligned vertical water-drainage paths on weathered non-bedded rock (32x8) with zero branch jumps.
    const float beddingCrossfade = smoothstep(0.02, 0.16, beddingFrequencyPerMeter);
    const float beddingAnisotropyWeight = beddingCrossfade * saturate(beddingFrequencyPerMeter * 0.50);
    const float drainageAnisotropyWeight =
        (1.0 - beddingCrossfade) * smoothstep(0.12, 0.28, weatheringAge) *
        (1.0 - smoothstep(0.20, 0.42, directionalDriftStrength)) *
        (1.0 - smoothstep(0.35, 0.62, organicLitterFraction)) * saturate(weatheringAge * (0.35 + 0.65 * porosity)) *
        0.72;
    float3 anisotropicGrain = float3(0.0, 0.0, 0.0);
    if (beddingAnisotropyWeight > 1.0e-4) {
        anisotropicGrain +=
            evaluatePeriodicGradientNoiseTwoDimensional(warpedTextureCoordinates, uint2(8u, 32u), seed + 487u) *
            beddingAnisotropyWeight;
    }
    if (drainageAnisotropyWeight > 1.0e-4) {
        anisotropicGrain +=
            evaluatePeriodicGradientNoiseTwoDimensional(warpedTextureCoordinates, uint2(32u, 8u), seed + 491u) *
            drainageAnisotropyWeight;
    }

    const float grainLogNormalized = saturate((log2(grainSizeMeters) + 9.0) * 0.10);
    const float coarseOctaveWeight = lerp(0.18, 0.56, grainLogNormalized);
    const float mediumOctaveWeight = lerp(0.32, 0.30, grainLogNormalized);
    const float fineOctaveWeight = lerp(0.32, 0.10, grainLogNormalized);
    const float microOctaveWeight = lerp(0.18, 0.04, grainLogNormalized);

    float heightScalar = 0.50 + (octaveCoarse.x * coarseOctaveWeight + octaveMedium.x * mediumOctaveWeight +
                                 octaveFine.x * fineOctaveWeight + octaveMicro.x * microOctaveWeight +
                                 anisotropicGrain.x * 0.18) *
                                    0.22;
    // Keep macro/medium octaves gentle so flat chiseled SDF rock faces never look like lumpy camo clay,
    // concentrating crisp tactile relief in fine anisotropic grain, hairline fractures, and stratified bedding.
    float2 heightTextureGradient = (octaveCoarse.yz * (coarseOctaveWeight * 0.08) +
                                    octaveMedium.yz * (mediumOctaveWeight * 0.13) +
                                    octaveFine.yz * (fineOctaveWeight * 0.15) +
                                    octaveMicro.yz * (microOctaveWeight * 0.10) +
                                    anisotropicGrain.yz * 0.12) *
                                   lerp(1.0, 0.65, weatheringAge);

    // 2. Single-pass power-of-two periodic cellular mineral crystals / pebbles (sharp when fresh, rounded when weathered).
    const uint grainPowerShift =
        clamp(uint(round(log2(clamp(tileWorldSpanMeters / max(grainSizeMeters * 5.5, 0.06), 4.0, 16.0)))), 2u, 4u);
    const uint grainPeriod = 1u << grainPowerShift;
    const PeriodicCellularSample primaryGrain = evaluatePeriodicCellularTwoDimensional(
        warpedTextureCoordinates, uint2(grainPeriod, grainPeriod), 0.86, seed + 577u);
    const float roundedClastProfile = 1.0 - smoothstep(0.05, 0.82, primaryGrain.nearestDistance);
    const float facetedCrystalProfile = smoothstep(0.03, 0.34, primaryGrain.edgeBisectorDistance);
    const float angularFacetWeight = (1.0 - weatheringAge) * smoothstep(0.05, 0.45, fractureDensity);
    const float grainShape = lerp(roundedClastProfile, facetedCrystalProfile, angularFacetWeight);
    const float grainWeight = lerp(0.10, 0.25, grainLogNormalized) * (1.0 - 0.55 * directionalDriftStrength);
    heightScalar += (grainShape - 0.5) * grainWeight;

    const float roundedSlopeScale = -smoothstep(0.05, 0.82, primaryGrain.nearestDistance) * (1.0 - roundedClastProfile);
    const float facetSlopeScale = smoothstep(0.0, 0.32, primaryGrain.edgeBisectorDistance) * (1.0 - facetedCrystalProfile);
    heightTextureGradient += lerp(primaryGrain.nearestTextureGradient * (roundedSlopeScale * 0.32),
                                  primaryGrain.edgeTextureGradient * (facetSlopeScale * 0.40), angularFacetWeight) *
                             grainWeight;

    float cavityOcclusion = 1.0 - (1.0 - grainShape) * grainWeight * 0.70;
    float mineralToneSignal =
        (octaveCoarse.x * 0.33 + octaveMedium.x * 0.33 + octaveFine.x * 0.19 + octaveMicro.x * 0.09 +
         anisotropicGrain.x * 0.20) +
        (primaryGrain.cellRandomTone - 0.5) * lerp(0.42, 0.72, grainLogNormalized);

    // 3. Domain-warped periodic cleavage & micro-fracture network (single 8x8 Voronoi lattice, smooth activation).
    if (fractureDensity > 0.04) {
        const float fractureActivation = smoothstep(0.04, 0.14, fractureDensity);
        const float2 crackCoordinates = unitTextureCoordinates + float2(octaveCoarse.x, octaveMedium.x) * 0.048;
        const PeriodicCellularSample majorCrack = evaluatePeriodicCellularTwoDimensional(
            crackCoordinates, uint2(8u, 8u), 0.90, seed + 733u);
        const float crackWidth = lerp(0.055, 0.145, weatheringAge) * lerp(0.75, 1.35, fractureDensity);
        const float majorCreaseMask = 1.0 - smoothstep(0.008, crackWidth, majorCrack.edgeBisectorDistance);
        const float majorCreaseSlope =
            (1.0 - majorCreaseMask) * smoothstep(0.0, crackWidth, majorCrack.edgeBisectorDistance);

        const float effectiveFracture = fractureDensity * fractureActivation;
        const float crackDepth = effectiveFracture * lerp(0.28, 0.16, weatheringAge);
        heightScalar -= majorCreaseMask * crackDepth;
        heightTextureGradient += majorCrack.edgeTextureGradient * (majorCreaseSlope * crackDepth * 1.35);
        cavityOcclusion *= 1.0 - majorCreaseMask * (0.38 * effectiveFracture);
        mineralToneSignal -= majorCreaseMask * (0.28 * effectiveFracture);
    }

    // 4. Periodic warped sedimentary bedding laminations (exact integer vertical period wraps seamlessly at v=0/1).
    float beddingColorShift = 0.0;
    if (beddingFrequencyPerMeter > 0.04) {
        const uint bedPeriod = clamp(uint(round(beddingFrequencyPerMeter * tileWorldSpanMeters)), 1u, 24u);
        const float bedActivation = saturate(beddingFrequencyPerMeter * 0.65);
        const float verticalWarp = octaveCoarse.x * 0.032 + octaveMedium.x * 0.010;
        const float2 verticalWarpGradient = octaveCoarse.yz * 0.032 + octaveMedium.yz * 0.010;
        const float bedPhaseRadians = (unitTextureCoordinates.y + verticalWarp) * (6.28318530718 * float(bedPeriod));
        const float bedFundamental = sin(bedPhaseRadians);
        const float bedHarmonic = sin(bedPhaseRadians * 2.0 + 0.9) * 0.45 + sin(bedPhaseRadians * 3.0 + 2.1) * 0.22;
        const float bedDerivativePhase =
            cos(bedPhaseRadians) + cos(bedPhaseRadians * 2.0 + 0.9) * 0.90 + cos(bedPhaseRadians * 3.0 + 2.1) * 0.66;
        const float bedProfile = (bedFundamental + bedHarmonic) * 0.60;
        const float2 bedGradient =
            (float2(0.0, 1.0) + verticalWarpGradient) * (bedDerivativePhase * 0.60 * float(bedPeriod));

        heightScalar += bedProfile * (0.22 * bedActivation);
        heightTextureGradient.x *= lerp(1.0, 0.72, bedActivation);
        heightTextureGradient += bedGradient * (0.30 * bedActivation * lerp(1.0, 0.75, weatheringAge));
        const float bedUndercut = 1.0 - smoothstep(-0.75, 0.10, bedProfile);
        cavityOcclusion *= 1.0 - bedUndercut * (0.24 * bedActivation);
        beddingColorShift = bedProfile * bedActivation;
    }

    // 5. Periodic oblique wind/flow drift ripples (exact integer torus automorphism => 100% seamless!).
    if (directionalDriftStrength > 0.04) {
        const float2 driftWarp = float2(octaveCoarse.x, octaveMedium.x) * 0.024;
        const float3 broadDrift =
            evaluatePeriodicObliqueDriftField(unitTextureCoordinates, driftWarp, uint2(2u, 8u), seed + 1019u);
        heightScalar += broadDrift.x * (0.15 * directionalDriftStrength);
        heightTextureGradient += broadDrift.yz * (0.095 * directionalDriftStrength);
        cavityOcclusion *= 1.0 - (1.0 - smoothstep(-0.65, 0.20, broadDrift.x)) * (0.10 * directionalDriftStrength);
        mineralToneSignal += broadDrift.x * (0.10 * directionalDriftStrength);
    }

    // 6. Micro-porosity pitting (reuses octaveMicro without extra noise octaves; wind-drifted grains fill open pores).
    const float openPoreFactor = porosity * (1.0 - 0.85 * directionalDriftStrength);
    if (openPoreFactor > 0.05) {
        const float poreDimple = saturate(-octaveMicro.x);
        heightScalar -= poreDimple * (0.075 * openPoreFactor);
        heightTextureGradient += octaveMicro.yz * (0.055 * openPoreFactor);
        cavityOcclusion *= 1.0 - poreDimple * (0.11 * openPoreFactor);
    }

    // 7. Fibrous organic litter / bryophyte cushion overlay settling in weathered low crevices.
    float organicMask = 0.0;
    float organicTuftZeroMean = 0.0;
    if (organicLitterFraction > 0.04) {
        const float tuftDeviation = 0.32 * octaveFine.x + 0.18 * octaveMicro.x;
        const float tuftHeight = 0.5 + tuftDeviation;
        const float creviceBias = saturate(1.15 - heightScalar);
        organicMask = saturate(organicLitterFraction * (0.65 + 0.35 * creviceBias) * (0.72 + 0.45 * tuftHeight));
        organicTuftZeroMean = tuftDeviation * organicMask;
        heightScalar = lerp(heightScalar, saturate(heightScalar * 0.65 + tuftHeight * 0.45), organicMask * 0.70);
        heightTextureGradient =
            lerp(heightTextureGradient, (octaveFine.yz * 0.18 + octaveMicro.yz * 0.10), organicMask * 0.55);
        cavityOcclusion *= 1.0 - (1.0 - tuftHeight) * organicMask * 0.20;
        mineralToneSignal = lerp(mineralToneSignal, (octaveFine.x * 0.55 + octaveMicro.x * 0.45), organicMask * 0.70);
    }

    // 8. Finalize physical linear albedo, perceptual roughness, tangent normal, height, and cavity AO.
    const float clampedHeight = saturate(heightScalar);
    const float clampedOcclusion = clamp(cavityOcclusion, 0.38, 1.0);
    const float3 mineralChromaticVariation = float3(
        1.0 + (mineralToneSignal * 0.85 + beddingColorShift * 0.65) * albedoContrastAmplitude,
        1.0 + (mineralToneSignal * 0.90 + beddingColorShift * 0.30) * albedoContrastAmplitude,
        1.0 + (mineralToneSignal * 0.95 - beddingColorShift * 0.25) * albedoContrastAmplitude);
    // Cavity darkening lives strictly in Normal+Roughness+AO.a (applied via Jimenez multi-bounce AO in deferred shading)
    // and fibrous organic litter uses zero-mean tuft chromatic modulation so dry baked albedo preserves exact mean-1.0
    // relative to mineralogyReferenceTint without crushing dark humus under cone AO.
    const float3 organicChromaticModulation = float3(
        1.0 + organicTuftZeroMean * 0.34,
        1.0 + organicTuftZeroMean * 0.46,
        1.0 + organicTuftZeroMean * 0.22);
    const float3 combinedChromaticScale =
        clamp(mineralChromaticVariation * organicChromaticModulation, float3(0.68), float3(1.36));
    float3 linearAlbedo = clamp(mineralogyTint * combinedChromaticScale, float3(0.008), float3(0.96));

    float perceptualRoughness = clamp(
        surfaceRoughnessBase + (0.5 - clampedHeight) * 0.14 - mineralToneSignal * 0.07 + organicMask * 0.10 +
        weatheringAge * 0.05,
        0.08, 0.98);

    // Baked regional moisture modulation (Lekner & Dorf 1988 porosity-weighted internal reflection darkening).
    float normalSlopeScale = reliefAmplitude * (1.85 / max(tileWorldSpanMeters, 0.5));
    if (moistureFraction > 0.01) {
        const float microBasinMask = 1.0 - smoothstep(0.18, 0.68, clampedHeight);
        const float3 leknerWetAlbedo =
            (linearAlbedo * (0.97963 * 0.529)) / max(float3(1.0) - 0.471 * linearAlbedo, float3(0.25));
        const float porousDarkenWeight =
            saturate(moistureFraction * (0.28 + 0.72 * porosity) * (0.75 + 0.25 * microBasinMask)) *
            (1.0 - 0.40 * organicMask);
        linearAlbedo = lerp(linearAlbedo, leknerWetAlbedo, porousDarkenWeight);

        const float localPool = saturate(moistureFraction * (0.55 + 0.45 * microBasinMask)) * (1.0 - 0.75 * organicMask);
        perceptualRoughness = lerp(perceptualRoughness, lerp(0.36, 0.12, localPool), localPool);
        normalSlopeScale *= lerp(1.0, 0.52, localPool);
    }

    const float2 scaledGradient =
        clamp(heightTextureGradient * normalSlopeScale, float2(-0.95, -0.95), float2(0.95, 0.95));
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

    // SDL binds a 1-slice 2D-array view starting at binding.layer on Metal, DX12, and Vulkan, so always write slice 0.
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
