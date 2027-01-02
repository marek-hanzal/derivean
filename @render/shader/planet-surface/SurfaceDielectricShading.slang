// Cohesive energy-conserving metallic/dielectric GGX/Smith microfacet shading helper (263 lines) for solid planetary
// surfaces using native fp16 (half/half3) Slang wave math for color, Fresnel, AO, and sky-sheen lobes (with float32
// GGX distribution denominator and overflow-safe <= 65000 HDR clamping).
// References: Fresnel (1823); Schlick (1994); Toksvig (2005); Walter et al. (2007); Burley (2012); Karis (2013);
// Lagarde & de Rousiers (2014); Jimenez et al. (2016); Kulla & Conty (2017); Chan (2018); Turquin (2019).
#pragma once

#include "planet-surface/SurfaceFlashlight.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SurfaceWaterOptics.slang"

// Jimenez et al. (2016) colored multi-bounce ambient occlusion in native fp16 wave math.
half3 evaluateMultiBounceAmbientOcclusionHalf(half visibility, half3 surfaceAlbedoRgb) {
    const half clampedVisibility = saturate(visibility);
    const half3 coefficientA = half(2.0404h) * surfaceAlbedoRgb - half3(0.3324h, 0.3324h, 0.3324h);
    const half3 coefficientB = half(-4.7951h) * surfaceAlbedoRgb + half3(0.6417h, 0.6417h, 0.6417h);
    const half3 coefficientC = half(2.7552h) * surfaceAlbedoRgb + half3(0.6903h, 0.6903h, 0.6903h);
    const half3 multiBounce =
        ((clampedVisibility * coefficientA + coefficientB) * clampedVisibility + coefficientC) * clampedVisibility;
    return max(half3(clampedVisibility, clampedVisibility, clampedVisibility), saturate(multiBounce));
}

float3 evaluateMultiBounceAmbientOcclusion(float visibility, float3 surfaceAlbedoRgb) {
    return float3(evaluateMultiBounceAmbientOcclusionHalf(half(saturate(visibility)), half3(saturate(surfaceAlbedoRgb))));
}

// Lagarde & de Rousiers (2014) Frostbite specular occlusion: suppresses grazing sky sheen inside dark crevices.
half evaluateSpecularAmbientOcclusionHalf(half normalDotView, half visibility, half perceptualRoughness) {
    const half clampedVisibility = saturate(visibility);
    const float occlusionExponent = exp2(-16.0 * float(perceptualRoughness) - 1.0);
    return half(saturate(pow(max(float(saturate(normalDotView) + clampedVisibility), 1.0e-4), occlusionExponent) - 1.0 +
                         float(clampedVisibility)));
}

// Softened Chan (2018) analytical micro-shadowing in native fp16 wave math.
half evaluateChanAnalyticalMicroShadowHalf(half normalDotLight, half cavityAmbientOcclusion) {
    const half aperture = half(2.0h) * cavityAmbientOcclusion * cavityAmbientOcclusion;
    const half rawShadow = saturate(saturate(normalDotLight) + aperture - half(1.0h));
    return clamp(lerp(half(1.0h), rawShadow, half(0.30h)), half(0.75h), half(1.0h));
}

// Lightweight directional albedo fit for Kulla-Conty (2017) / Turquin (2019) multi-scatter GGX energy compensation.
half evaluateDielectricDirectionalAlbedoHalf(half normalDotView, half perceptualRoughness) {
    const half roughnessSquared = perceptualRoughness * perceptualRoughness;
    const half oneMinusCosine = half(1.0h) - saturate(normalDotView);
    const half oneMinusSquared = oneMinusCosine * oneMinusCosine;
    const half grazingCurve = oneMinusSquared * oneMinusSquared;
    return clamp(half(1.0h) - roughnessSquared * (half(0.28h) + half(0.42h) * grazingCurve), half(0.28h), half(1.0h));
}

void accumulateSurfaceSolidDirectLightHalf(
    float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit,
    float3 incidentIrradianceOverPiRgb, float microfacetAlpha, float minimumLightMicrofacetAlpha,
    half3 specularReflectanceF0, half specularCoherence, half cavityAmbientOcclusion,
    half externalHeightMicroShadow, half3 multiScatterSpecularGainRgb, inout half3 diffuseIrradianceInOut,
    inout half3 specularRadianceInOut
) {
    const float peakIrradiance = max(incidentIrradianceOverPiRgb.x,
                                     max(incidentIrradianceOverPiRgb.y, incidentIrradianceOverPiRgb.z));
    if (peakIrradiance <= 1.0e-7) {
        return;
    }
    const float geometricFacing = dot(geometricNormalUnit, lightDirectionUnit);
    const half geometricHorizonGate = half(smoothstep(-0.06, 0.06, geometricFacing));
    if (geometricHorizonGate <= half(1.0e-4h)) {
        return;
    }
    const half rawNormalDotLight = half(saturate(dot(shadingNormalUnit, lightDirectionUnit)));
    const half normalDotLight = rawNormalDotLight * geometricHorizonGate;
    const half analyticalMicroShadow = evaluateChanAnalyticalMicroShadowHalf(rawNormalDotLight, cavityAmbientOcclusion);
    const half combinedMicroShadow = min(analyticalMicroShadow, externalHeightMicroShadow);
    const half3 safeIncidentIrradiance = clampLinearRadianceToSafeHalf3(incidentIrradianceOverPiRgb);
    const half3 fresnelLightRgb =
        evaluateConductorAndDielectricSchlickFresnelHalf(normalDotLight, specularReflectanceF0) * specularCoherence;
    const half3 diffuseIncrement =
        safeIncidentIrradiance *
        ((half3(1.0h, 1.0h, 1.0h) - fresnelLightRgb) * (normalDotLight * combinedMicroShadow));
    diffuseIrradianceInOut = min(
        diffuseIrradianceInOut + diffuseIncrement,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    if (specularCoherence > half(1.0e-3h) && normalDotLight > half(0.0h)) {
        const float effectiveLightMicrofacetAlpha = max(microfacetAlpha, minimumLightMicrofacetAlpha);
        float viewDotHalf = 0.0;
        const float distributionVisibility = evaluateMicrofacetDistributionVisibilityCosine(
            shadingNormalUnit, viewDirectionUnit, lightDirectionUnit, effectiveLightMicrofacetAlpha, viewDotHalf);
        if (distributionVisibility > 0.0) {
            const half3 specularFresnel =
                evaluateConductorAndDielectricSchlickFresnelHalf(half(viewDotHalf), specularReflectanceF0);
            const float specularGainScale =
                distributionVisibility * (float(specularCoherence) * atmosphericPi * float(combinedMicroShadow) *
                                          float(geometricHorizonGate));
            const half3 specularIncrement = clampLinearRadianceToSafeHalf3(
                incidentIrradianceOverPiRgb * float3(multiScatterSpecularGainRgb * specularFresnel) * specularGainScale);
            specularRadianceInOut = min(
                specularRadianceInOut + specularIncrement,
                half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                      half(maximumSafeHalfFloatRadiance)));
        }
    }
}

float3 evaluateDielectricSolidSurfaceRadiance(
    float3 surfaceAlbedoRgb, float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit,
    float4 surfaceOpticalChannels, float unresolvedMicroNormalVariance, float snowCrystalSparkle,
    float3 diffuseSkyAndBounceIrradianceRgb, float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPiRgb, SurfaceFlashlightLightSample flashlightSample,
    float cavityAmbientOcclusion = 1.0, float ambientOcclusionVisibility = 1.0, float directHeightMicroShadow = 1.0,
    bool usePreResolvedRoughness = false, float vegetationVelvetWeight = 0.0, float metallic = 0.0,
    float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
) {
    const half baseRoughness = half(clamp(surfaceOpticalChannels.x, 0.08, 0.98));
    const half wetness = half(saturate(surfaceOpticalChannels.y));
    const half exposedBedrockStrata = half(saturate(surfaceOpticalChannels.z));
    const half snowIceCover = half(saturate(surfaceOpticalChannels.w));
    const half clampedMetallic = half(saturate(metallic));
    const half3 boundedAlbedoRgb = half3(clamp(surfaceAlbedoRgb, float3(0.0, 0.0, 0.0), float3(0.98, 0.98, 0.98)));

    // Pre-resolved layered roughness preserves crisp micro-puddles (0.10) vs matte dry bedrock (0.82..0.94).
    half resolvedBaseRoughness = baseRoughness;
    if (!usePreResolvedRoughness) {
        resolvedBaseRoughness = clamp(lerp(baseRoughness, half(0.14h), wetness), half(0.08h), half(0.98h));
    }
    const half perceptualRoughness = half(clamp(
        sqrt(float(resolvedBaseRoughness * resolvedBaseRoughness) +
             unresolvedMicroNormalVariance * (1.0 - 0.65 * float(wetness))),
        0.08, 0.98));
    const float microfacetAlpha = clamp(float(perceptualRoughness) * float(perceptualRoughness), 0.015, 0.96);

    // Physical dielectric normal reflectance: dry rock [0.025..0.035], ice 0.0179 (n=1.309), water film 0.02037.
    const half baseRockNormalReflectance = lerp(half(0.025h), half(0.035h), exposedBedrockStrata);
    const half iceBlendedNormalReflectance = lerp(baseRockNormalReflectance, half(0.0179h), snowIceCover);
    const half dielectricNormalReflectance =
        lerp(iceBlendedNormalReflectance, half(liquidWaterNormalFresnelReflectance), wetness);
    const half3 specularReflectanceF0 = lerp(
        half3(dielectricNormalReflectance, dielectricNormalReflectance, dielectricNormalReflectance), boundedAlbedoRgb,
        clampedMetallic);
    const half3 diffuseAlbedoRgb = boundedAlbedoRgb * (half(1.0h) - clampedMetallic);

    const half dielectricSpecularCoherence = half(1.0 - smoothstep(0.18, 0.78, float(perceptualRoughness)));
    const half effectiveSpecularCoherence = max(dielectricSpecularCoherence, clampedMetallic);
    const half normalDotView = half(saturate(dot(shadingNormalUnit, viewDirectionUnit)));
    const half directionalAlbedo = evaluateDielectricDirectionalAlbedoHalf(normalDotView, perceptualRoughness);
    const half3 multiScatterSpecularGainRgb =
        half3(1.0h, 1.0h, 1.0h) + specularReflectanceF0 * (half(1.0h) / directionalAlbedo - half(1.0h));
    const half clampedCavityOcclusion = half(clamp(cavityAmbientOcclusion, 0.15, 1.0));
    const half clampedHeightMicroShadow = half(clamp(directHeightMicroShadow, 0.18, 1.0));

    half3 directDiffuseIrradiance = half3(0.0h, 0.0h, 0.0h);
    half3 directSpecularRadiance = half3(0.0h, 0.0h, 0.0h);
    accumulateSurfaceSolidDirectLightHalf(
        shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPiRgb,
        microfacetAlpha, 0.0, specularReflectanceF0, effectiveSpecularCoherence, clampedCavityOcclusion,
        clampedHeightMicroShadow, multiScatterSpecularGainRgb, directDiffuseIrradiance, directSpecularRadiance);
    accumulateSurfaceSolidDirectLightHalf(
        shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, moonDirectionUnit, directMoonIrradianceOverPiRgb,
        microfacetAlpha, 0.0, specularReflectanceF0, effectiveSpecularCoherence, clampedCavityOcclusion, half(1.0h),
        multiScatterSpecularGainRgb, directDiffuseIrradiance, directSpecularRadiance);
    if (flashlightSample.valid > 0.0) {
        accumulateSurfaceSolidDirectLightHalf(
            shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, flashlightSample.directionToLightUnit,
            flashlightSample.incidentIrradianceRgb, microfacetAlpha, 0.06, specularReflectanceF0,
            effectiveSpecularCoherence, clampedCavityOcclusion, half(1.0h), multiScatterSpecularGainRgb,
            directDiffuseIrradiance, directSpecularRadiance);
    }

    // Physically-clamped microfacet sparkle glint on snow, glossy wet rock, crystalline quartz, and metallic veins.
    if ((snowIceCover > half(0.01h) || wetness > half(0.35h) || clampedMetallic > half(0.05h) ||
         usePreResolvedRoughness) &&
        snowCrystalSparkle > 1.0e-4) {
        const float sunGeometricGate = smoothstep(0.0, 0.08, dot(geometricNormalUnit, sunDirectionUnit));
        const float3 sunHalfVector = viewDirectionUnit + sunDirectionUnit;
        const float halfLengthSquared = dot(sunHalfVector, sunHalfVector);
        if (sunGeometricGate > 0.0 && halfLengthSquared > 1.0e-8) {
            const float normalDotHalf = saturate(dot(shadingNormalUnit, sunHalfVector * rsqrt(halfLengthSquared)));
            const float normalDotHalfSquared = normalDotHalf * normalDotHalf;
            const float normalDotHalfFourth = normalDotHalfSquared * normalDotHalfSquared;
            const float normalDotHalfEighth = normalDotHalfFourth * normalDotHalfFourth;
            const float normalDotHalfSixteenth = normalDotHalfEighth * normalDotHalfEighth;
            const float glintEnvelope = usePreResolvedRoughness ? 1.0 : (normalDotHalfSixteenth * normalDotHalfFourth);
            const float glintGain = usePreResolvedRoughness
                ? min(0.68 * snowCrystalSparkle, 0.85)
                : (0.32 * max(float(snowIceCover), float(clampedMetallic)) * snowCrystalSparkle * glintEnvelope);
            const half3 glintTintRgb =
                lerp(half3(1.0h, 1.0h, 1.0h), max(boundedAlbedoRgb, half3(0.25h, 0.25h, 0.25h)), clampedMetallic);
            const half3 glintRadiance = clampLinearRadianceToSafeHalf3(
                directSolarIrradianceOverPiRgb * float3(glintTintRgb) *
                (glintGain * sunGeometricGate * float(clampedHeightMicroShadow)));
            directSpecularRadiance = min(
                directSpecularRadiance + glintRadiance,
                half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                      half(maximumSafeHalfFloatRadiance)));
        }
    }

    const half clampedAmbientOcclusion = half(saturate(ambientOcclusionVisibility));
    const half3 safeSkyBounceIrradiance = clampLinearRadianceToSafeHalf3(diffuseSkyAndBounceIrradianceRgb);
    const half3 multiBounceAmbientOcclusion =
        evaluateMultiBounceAmbientOcclusionHalf(clampedAmbientOcclusion, boundedAlbedoRgb);
    const half specularOcclusion =
        (clampedAmbientOcclusion < half(0.999h) &&
         (effectiveSpecularCoherence > half(1.0e-3h) || vegetationVelvetWeight > 1.0e-4))
            ? evaluateSpecularAmbientOcclusionHalf(normalDotView, clampedAmbientOcclusion, perceptualRoughness)
            : half(1.0h);
    const half3 roughFresnelViewRgb =
        evaluateConductorAndDielectricRoughFresnelHalf(normalDotView, perceptualRoughness, specularReflectanceF0);
    const half oneMinusRoughness = half(1.0h) - perceptualRoughness;
    const half smoothnessSquared = oneMinusRoughness * oneMinusRoughness;
    const half dielectricSkyScale =
        smoothnessSquared * (half(0.12h) + half(0.88h) * max(wetness, half(0.45h) * snowIceCover)) *
        dielectricSpecularCoherence;
    const half conductorSkyScale = half(0.35h) + half(0.65h) * smoothnessSquared;
    const half3 skySheenWeightRgb =
        roughFresnelViewRgb * (lerp(dielectricSkyScale, conductorSkyScale, clampedMetallic) * specularOcclusion);
    const half oneMinusNormalDotView = half(1.0h) - normalDotView;
    const half horizonGrazing = oneMinusNormalDotView * oneMinusNormalDotView;
    const half3 skyReflectionRadiance =
        clampLinearRadianceToSafeHalf3(float3(safeSkyBounceIrradiance) * float(half(1.0h) + half(1.25h) * horizonGrazing));
    const half3 snowAmbientTintRgb =
        lerp(half3(1.0h, 1.0h, 1.0h), half3(0.88h, 0.95h, 1.08h), snowIceCover * half(0.60h));

    // Subtle multi-scatter rough dielectric energy recovery + matte grazing foliage velvet scatter on turf blades.
    const half roughDiffuseRecovery =
        usePreResolvedRoughness
            ? (half(1.0h) + half(0.06h) * perceptualRoughness * (half(1.0h) - directionalAlbedo))
            : half(1.0h);
    const half foliageVelvetBoost =
        half(saturate(vegetationVelvetWeight)) * oneMinusNormalDotView * horizonGrazing * half(0.14h) * specularOcclusion;
    const half3 occludedSkyIrradiance = safeSkyBounceIrradiance * multiBounceAmbientOcclusion * snowAmbientTintRgb;
    const half3 microBounceIrradiance = clampLinearRadianceToSafeHalf3(screenSpaceMicroBounceIrradianceRgb);
    const half3 indirectDiffuseIrradiance = min(
        occludedSkyIrradiance + microBounceIrradiance,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    // Direct diffuse already applies per-light (1 - F(H.L)) Fresnel transmission; apply view-grazing sky-sheen
    // conservation only to indirect sky/bounce irradiance so sunlit surfaces are never double-attenuated.
    const half3 effectiveDiffuseIrradiance = min(
        (half3(1.0h, 1.0h, 1.0h) - skySheenWeightRgb) * indirectDiffuseIrradiance + directDiffuseIrradiance,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    const half3 diffuseRadiance =
        diffuseAlbedoRgb * (roughDiffuseRecovery + foliageVelvetBoost) * effectiveDiffuseIrradiance;
    const half3 totalReflectedRadiance = min(
        diffuseRadiance + directSpecularRadiance + skySheenWeightRgb * skyReflectionRadiance,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    return float3(totalReflectedRadiance);
}

static const float3 clayGeometryLinearAlbedoRgb = float3(0.42, 0.42, 0.42);
static const float clayGeometryDielectricRoughness = 0.86;

// Neutral matte grey dielectric clay evaluation over pure geometric normals (zero textures, normal maps, or micro-bump).
float3 evaluateClayGeometrySolidSurfaceRadiance(
    float3 geometricNormalUnit, float3 viewDirectionUnit, float3 diffuseSkyAndBounceIrradianceRgb,
    float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPiRgb, SurfaceFlashlightLightSample flashlightSample,
    float ambientOcclusionVisibility, float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
) {
    return evaluateDielectricSolidSurfaceRadiance(
        clayGeometryLinearAlbedoRgb, geometricNormalUnit, geometricNormalUnit, viewDirectionUnit,
        float4(clayGeometryDielectricRoughness, 0.0, 0.0, 0.0), 0.0, 0.0, diffuseSkyAndBounceIrradianceRgb,
        sunDirectionUnit, directSolarIrradianceOverPiRgb, moonDirectionUnit, directMoonIrradianceOverPiRgb,
        flashlightSample, 1.0, saturate(ambientOcclusionVisibility), 1.0, true, 0.0, 0.0,
        screenSpaceMicroBounceIrradianceRgb);
}
