// Cohesive procedural PBR triplanar sampling & Height-Blend library (282 lines): hardware-mipmapped 8x-anisotropic
// triplanar PBR cache sampling, exact-endpoint symmetric crevice-first Height-Blend (Mishkinis 2013), strata-aligned
// cliff projection, Mikkelsen (2010, 2020) tangent-plane surface-gradient projection, and Lekner & Dorf (1988) wetness.
// References: Toksvig (2005); Mikkelsen (2010, 2020); Mishkinis (2013); Lekner & Dorf (1988) (docs/credits.md).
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
// (ZERO ddx/ddy quad bleeding or silhouette halos, 100% replay-deterministic hardware trilinear+anisotropic mipmaps).
// Steep wall projections track geological bedding orientation via stratigraphicHeightMeters when strata dip.
TriplanarProceduralPbrSample sampleCachedProceduralPbrTriplanar(
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray,
    float cacheLayerIndex, float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float3 materialCoordinatesMeters, float stratigraphicHeightMeters,
    float stratigraphicDipExposure, float3 surfaceNormalChartUnit, float horizontalFootprintMeters,
    float verticalFootprintMeters, float isotropicFootprintMeters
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

    const float strataAlignedVerticalMeters =
        lerp(materialCoordinatesMeters.y, stratigraphicHeightMeters, saturate(stratigraphicDipExposure) * 0.85);
    const float3 scaledGroundPosition = materialCoordinatesMeters * inverseTileSpanPerMeter;
    const float3 scaledCliffPosition =
        float3(materialCoordinatesMeters.x, strataAlignedVerticalMeters, materialCoordinatesMeters.z) *
        inverseTileSpanPerMeter;

    float3 accumulatedLinearAlbedo = float3(0.0, 0.0, 0.0);
    float accumulatedHeight = 0.0;
    float accumulatedRoughness = 0.0;
    float accumulatedOcclusion = 0.0;
    float3 accumulatedChartGradient = float3(0.0, 0.0, 0.0);
    float accumulatedWeight = 0.0;

    // X-facing cliff walls (YZ plane: u = z, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.x > 0.0) {
        const float2 textureCoordinatesX = scaledCliffPosition.zy;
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
        const float2 textureCoordinatesY = scaledGroundPosition.xz;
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

    // Z-facing cliff walls (XY plane: u = x, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.z > 0.0) {
        const float2 textureCoordinatesZ = scaledCliffPosition.xy;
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

// Symmetric crevice-first exact-endpoint Height-Blend (Mishkinis 2013): soft/porous overlays (sand, humus, moss, snow)
// settle into primary micro-crevices, macro joints, and concave inner corners first while sharp raised rock ridges
// protrude crisply through. Strictly symmetric under (primary <-> secondary, blend -> 1 - blend) for zero 0.50 pop.
float computeHeightBlendSecondaryWeight(
    float primaryHeight, float secondaryHeight, float linearSecondaryBlend, float heightBlendContrast,
    float primaryHardnessProxy, float secondaryHardnessProxy, float fractureProximity, float signedCurvature,
    float isotropicFootprintMeters = 0.01
) {
    const float clampedBlend = saturate(linearSecondaryBlend);
    if (clampedBlend <= 1.0e-4) {
        return 0.0;
    }
    if (clampedBlend >= 1.0 - 1.0e-4) {
        return 1.0;
    }
    const float distanceAntiAlias = smoothstep(0.025, 0.22, max(isotropicFootprintMeters, 0.001));
    const float endpointEnvelope = smoothstep(0.0, 0.08, clampedBlend) * smoothstep(0.0, 0.08, 1.0 - clampedBlend) *
                                   (1.0 - 0.55 * distanceAntiAlias);
    const float structuralRecessBias =
        (saturate(fractureProximity) * 0.22 - clamp(signedCurvature, -1.0, 1.0) * 0.16) *
        (1.0 - 0.65 * distanceAntiAlias);
    const float effectivePrimaryHeight = primaryHeight - primaryHardnessProxy * structuralRecessBias;
    const float effectiveSecondaryHeight = secondaryHeight - secondaryHardnessProxy * structuralRecessBias;
    const float signedContrast =
        (clampedBlend - 0.5) * 2.0 + (effectiveSecondaryHeight - effectivePrimaryHeight) * 1.15 * endpointEnvelope;
    const float rampHalfWidth = clamp(heightBlendContrast * 1.15 + distanceAntiAlias * 0.34, 0.08, 0.56);
    return smoothstep(-rampHalfWidth, rampHalfWidth, signedContrast);
}

// Hue-preserving luminance-anchored endpoint reconstruction from a packed linear blend: anchors surficial overlays to
// local darkening so shadowed crevices never glow neon, bounds bedrock chromaticity against channel inversion (zero
// magenta shift), and converges C1-smoothly to meanLinearAlbedoRgb at both blend -> 0 and blend -> 1 (zero 0.005 pop).
void reconstructHeightBlendMaterialEndpoints(
    float3 meanLinearAlbedoRgb, float meanRoughness, float3 primaryReferenceTint, float3 secondaryReferenceTint,
    float primaryReferenceRoughness, float secondaryReferenceRoughness, float primaryBedrockIndicator,
    float secondaryBedrockIndicator, float linearSecondaryBlend, out float3 primaryEndpointAlbedoOut,
    out float3 secondaryEndpointAlbedoOut, out float primaryEndpointRoughnessOut,
    out float secondaryEndpointRoughnessOut
) {
    const float clampedBlend = saturate(linearSecondaryBlend);
    const float3 lumaCoefficients = float3(0.2126, 0.7152, 0.0722);
    const float3 referenceLinearMix = lerp(primaryReferenceTint, secondaryReferenceTint, clampedBlend);
    const float meanLuminance = max(dot(meanLinearAlbedoRgb, lumaCoefficients), 0.008);
    const float referenceLuminance = max(dot(referenceLinearMix, lumaCoefficients), 0.015);
    const float luminanceScale = clamp(meanLuminance / referenceLuminance, 0.42, 1.75);
    const float overlayLuminanceScale = clamp(meanLuminance / referenceLuminance, 0.40, 1.08);

    const float3 primaryAnchored = clamp(primaryReferenceTint * luminanceScale, float3(0.008), float3(0.96));
    const float3 secondaryAnchored = clamp(secondaryReferenceTint * luminanceScale, float3(0.008), float3(0.96));
    if (primaryBedrockIndicator > secondaryBedrockIndicator + 0.5) {
        // Primary is local bedrock (arbitrary true hue), secondary is luminance- and chroma-anchored surficial overlay.
        const float3 rawOverlayAnchored =
            clamp(secondaryReferenceTint * overlayLuminanceScale, float3(0.008), float3(0.96));
        const float overlayLuminance = max(dot(rawOverlayAnchored, lumaCoefficients), 0.008);
        const float3 meanHueAtOverlayLuminance =
            clamp(meanLinearAlbedoRgb * (overlayLuminance / meanLuminance), float3(0.008), float3(0.96));
        const float3 overlayAnchored = lerp(rawOverlayAnchored, meanHueAtOverlayLuminance, 0.50);
        secondaryEndpointAlbedoOut = lerp(overlayAnchored, meanLinearAlbedoRgb, smoothstep(0.84, 0.99, clampedBlend));

        const float primaryWeight = max(1.0 - clampedBlend, 0.35);
        const float3 rawSolvedPrimary =
            (meanLinearAlbedoRgb - secondaryEndpointAlbedoOut * clampedBlend) / primaryWeight;
        const float solvedPrimaryLuminance = max(dot(max(rawSolvedPrimary, float3(0.008)), lumaCoefficients), 0.008);
        const float3 meanHueAtSolvedLuminance =
            clamp(meanLinearAlbedoRgb * (solvedPrimaryLuminance / meanLuminance), float3(0.008), float3(0.96));
        const float3 boundedSolvedPrimary = clamp(
            rawSolvedPrimary,
            max(min(meanHueAtSolvedLuminance, primaryAnchored) * 0.92, float3(0.008)),
            min(max(meanHueAtSolvedLuminance, primaryAnchored) * 1.08, float3(0.96)));
        const float solveConfidence = smoothstep(0.04, 0.18, 1.0 - clampedBlend);
        const float3 resolvedPrimary = lerp(primaryAnchored, boundedSolvedPrimary, solveConfidence);
        primaryEndpointAlbedoOut =
            clamp(lerp(meanLinearAlbedoRgb, resolvedPrimary, smoothstep(0.0, 0.12, clampedBlend)), float3(0.008),
                  float3(0.96));
    } else if (secondaryBedrockIndicator > primaryBedrockIndicator + 0.5) {
        // Primary is luminance- and chroma-anchored surficial overlay, secondary is local bedrock (arbitrary true hue).
        const float3 rawOverlayAnchored =
            clamp(primaryReferenceTint * overlayLuminanceScale, float3(0.008), float3(0.96));
        const float overlayLuminance = max(dot(rawOverlayAnchored, lumaCoefficients), 0.008);
        const float3 meanHueAtOverlayLuminance =
            clamp(meanLinearAlbedoRgb * (overlayLuminance / meanLuminance), float3(0.008), float3(0.96));
        const float3 overlayAnchored = lerp(rawOverlayAnchored, meanHueAtOverlayLuminance, 0.50);
        primaryEndpointAlbedoOut = lerp(meanLinearAlbedoRgb, overlayAnchored, smoothstep(0.0, 0.16, clampedBlend));

        const float secondaryWeight = max(clampedBlend, 0.35);
        const float3 rawSolvedSecondary =
            (meanLinearAlbedoRgb - primaryEndpointAlbedoOut * (1.0 - clampedBlend)) / secondaryWeight;
        const float solvedSecondaryLuminance =
            max(dot(max(rawSolvedSecondary, float3(0.008)), lumaCoefficients), 0.008);
        const float3 meanHueAtSolvedLuminance =
            clamp(meanLinearAlbedoRgb * (solvedSecondaryLuminance / meanLuminance), float3(0.008), float3(0.96));
        const float3 boundedSolvedSecondary = clamp(
            rawSolvedSecondary,
            max(min(meanHueAtSolvedLuminance, secondaryAnchored) * 0.92, float3(0.008)),
            min(max(meanHueAtSolvedLuminance, secondaryAnchored) * 1.08, float3(0.96)));
        const float solveConfidence = smoothstep(0.06, 0.24, clampedBlend);
        const float3 resolvedSecondary = lerp(secondaryAnchored, boundedSolvedSecondary, solveConfidence);
        secondaryEndpointAlbedoOut =
            clamp(lerp(resolvedSecondary, meanLinearAlbedoRgb, smoothstep(0.88, 1.0, clampedBlend)), float3(0.008),
                  float3(0.96));
    } else {
        const float3 anchoredMean = lerp(primaryAnchored, secondaryAnchored, clampedBlend);
        const float3 boundedChromaticShift =
            clamp(meanLinearAlbedoRgb - anchoredMean, -anchoredMean * 0.25, anchoredMean * 0.30);
        const float3 primaryCandidate =
            clamp(primaryAnchored + boundedChromaticShift * (1.0 - clampedBlend), float3(0.008), float3(0.96));
        const float3 secondaryCandidate =
            clamp(secondaryAnchored + boundedChromaticShift * clampedBlend, float3(0.008), float3(0.96));
        primaryEndpointAlbedoOut = lerp(meanLinearAlbedoRgb, primaryCandidate, smoothstep(0.0, 0.14, clampedBlend));
        secondaryEndpointAlbedoOut =
            lerp(secondaryCandidate, meanLinearAlbedoRgb, smoothstep(0.86, 1.0, clampedBlend));
    }

    const float referenceRoughnessMix = lerp(primaryReferenceRoughness, secondaryReferenceRoughness, clampedBlend);
    const float roughnessOffset = meanRoughness - referenceRoughnessMix;
    primaryEndpointRoughnessOut = clamp(primaryReferenceRoughness + roughnessOffset, 0.10, 0.97);
    secondaryEndpointRoughnessOut = clamp(secondaryReferenceRoughness + roughnessOffset, 0.10, 0.97);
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
