// Symmetric crevice-first exact-endpoint Height-Blend (Mishkinis 2013), hue-preserving endpoint reconstruction, and
// physically based porosity-driven Lekner & Dorf (1988) wetness modulation (<= 195 lines).
// References: Mishkinis (2013); Lekner & Dorf (1988) (docs/credits.md).
#pragma once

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

// Physically based porosity-driven wetness modulation (Lekner & Dorf 1988):
// Porous soils/sandstones absorb dampness into pores (strong darkening while staying authentically matte until liquid
// saturation pools in micro-basins), whereas low-porosity dense rock forms a surface water sheen strictly under high
// liquid contact (shorelines, active streams, live rain), never varnishing dry or lightly humid mountain peaks.
void applyPorosityDrivenSurfaceWetness(
    float runtimeWetness, float bakedMoistureFraction, float porosity, float microHeight, float organicVelvetFraction,
    float snowIceCover, float slopeGradient, inout float3 linearAlbedoRgbInOut, inout float perceptualRoughnessInOut,
    out float effectiveFilmWetnessOut, out float wetNormalFlatteningOut
) {
    effectiveFilmWetnessOut = 0.0;
    wetNormalFlatteningOut = 1.0;
    const float dryGroundWetness = saturate(runtimeWetness) * (1.0 - saturate(snowIceCover));
    if (dryGroundWetness <= 0.05) {
        return;
    }
    const half clampedPorosity = half(saturate(porosity));
    const half clampedOrganic = half(saturate(organicVelvetFraction));
    const half dryGroundWetnessHalf = half(dryGroundWetness);
    const half microBasinMask = half(1.0 - smoothstep(0.18, 0.68, saturate(microHeight)));
    const half incrementalWetness = saturate(dryGroundWetnessHalf - half(saturate(bakedMoistureFraction)) * half(0.70h));
    const half3 albedoHalf = half3(saturate(linearAlbedoRgbInOut));
    const half3 leknerWetAlbedo =
        (albedoHalf * half(0.97963 * 0.529)) /
        max(half3(1.0h, 1.0h, 1.0h) - half(0.471h) * albedoHalf, half3(0.25h, 0.25h, 0.25h));
    const half porousDarkenStrength =
        saturate(incrementalWetness * (half(0.24h) + half(0.76h) * clampedPorosity) *
                 (half(0.78h) + half(0.22h) * microBasinMask)) *
        (half(1.0h) - half(0.42h) * clampedOrganic);
    linearAlbedoRgbInOut = float3(lerp(albedoHalf, leknerWetAlbedo, porousDarkenStrength));

    // Physical porosity roughness law in native fp16 wave math.
    const half roughnessHalf = half(clamp(perceptualRoughnessInOut, 0.08, 0.98));
    const half dampBlend = half(smoothstep(0.24, 0.85, dryGroundWetness));
    const half targetDampMineralRoughness = min(roughnessHalf, lerp(half(0.26h), half(0.72h), clampedPorosity));
    const half dampMineralRoughness = lerp(roughnessHalf, targetDampMineralRoughness, dampBlend);
    const half dampOrganicRoughness = lerp(roughnessHalf, max(roughnessHalf * half(0.90h), half(0.78h)), dampBlend);
    const half dampCrestRoughness = lerp(dampMineralRoughness, dampOrganicRoughness, clampedOrganic);

    const half localBasinWetness = saturate(dryGroundWetnessHalf + half(0.22h) * microBasinMask - half(0.16h));
    const half poolingFilm = half(smoothstep(0.56, 0.92, float(localBasinWetness))) *
                             half(1.0 - smoothstep(0.16, 0.40, slopeGradient)) * (half(1.0h) - half(0.90h) * clampedOrganic);
    perceptualRoughnessInOut =
        float(clamp(min(dampCrestRoughness, lerp(dampCrestRoughness, half(0.14h), poolingFilm)), half(0.10h), half(0.97h)));
    const half rockSheetFilm =
        half(smoothstep(0.46, 0.90, dryGroundWetness)) * lerp(half(0.52h), half(0.08h), clampedPorosity);
    effectiveFilmWetnessOut = float(lerp(rockSheetFilm, half(1.0h), poolingFilm) * (half(1.0h) - half(0.85h) * clampedOrganic));
    wetNormalFlatteningOut = float(half(1.0h) - half(0.52h) * poolingFilm);
}
