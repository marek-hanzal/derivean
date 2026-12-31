// Energy-conserving dielectric GGX/Smith microfacet shading for solid planetary surfaces with Jimenez et al. (2016)
// multi-bounce colored ambient occlusion, Lagarde & de Rousiers (2014) specular occlusion, Chan (2018) analytical
// micro-shadowing, and Kulla-Conty (2017) / Turquin (2019) multi-scatter GGX energy compensation.
// References: Fresnel (1823); Schlick (1994); Toksvig (2005); Walter et al. (2007); Lagarde & de Rousiers (2014);
// Jimenez et al. (2016); Kulla & Conty (2017); Chan (2018); Turquin (2019) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceFlashlight.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "world/SurfaceWaterOptics.slang"

// Jimenez et al. (2016) colored multi-bounce ambient occlusion: preserves warm/cool cavity bounce instead of dead grey.
float3 evaluateMultiBounceAmbientOcclusion(float visibility, float3 surfaceAlbedoRgb) {
    const float clampedVisibility = saturate(visibility);
    const float3 coefficientA = 2.0404 * surfaceAlbedoRgb - 0.3324;
    const float3 coefficientB = -4.7951 * surfaceAlbedoRgb + 0.6417;
    const float3 coefficientC = 2.7552 * surfaceAlbedoRgb + 0.6903;
    const float3 multiBounce =
        ((clampedVisibility * coefficientA + coefficientB) * clampedVisibility + coefficientC) * clampedVisibility;
    return max(float3(clampedVisibility, clampedVisibility, clampedVisibility), saturate(multiBounce));
}

// Lagarde & de Rousiers (2014) Frostbite specular occlusion: suppresses grazing sky sheen inside dark crevices.
float evaluateSpecularAmbientOcclusion(float normalDotView, float visibility, float perceptualRoughness) {
    const float clampedVisibility = saturate(visibility);
    const float occlusionExponent = exp2(-16.0 * perceptualRoughness - 1.0);
    return saturate(pow(max(saturate(normalDotView) + clampedVisibility, 1.0e-4), occlusionExponent) - 1.0 +
                    clampedVisibility);
}

// Softened Chan (2018) analytical micro-shadowing preserving natural crevice fill without crushing sun to black ink.
float evaluateChanAnalyticalMicroShadow(float normalDotLight, float cavityAmbientOcclusion) {
    const float aperture = 2.0 * cavityAmbientOcclusion * cavityAmbientOcclusion;
    const float rawShadow = saturate(saturate(normalDotLight) + aperture - 1.0);
    return clamp(lerp(1.0, rawShadow, 0.30), 0.75, 1.0);
}

// Lightweight directional albedo fit for Kulla-Conty (2017) / Turquin (2019) multi-scatter GGX energy compensation.
float evaluateDielectricDirectionalAlbedo(float normalDotView, float perceptualRoughness) {
    const float roughnessSquared = perceptualRoughness * perceptualRoughness;
    const float oneMinusCosine = 1.0 - saturate(normalDotView);
    const float grazingCurve = oneMinusCosine * oneMinusCosine * oneMinusCosine * oneMinusCosine;
    return clamp(1.0 - roughnessSquared * (0.28 + 0.42 * grazingCurve), 0.28, 1.0);
}

void accumulateDielectricSolidDirectLight(
    float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit,
    float3 incidentIrradianceOverPiRgb, float microfacetAlpha, float minimumLightMicrofacetAlpha,
    float dielectricNormalReflectance, float specularCoherence, float cavityAmbientOcclusion,
    float externalHeightMicroShadow, float multiScatterSpecularGain, inout float3 diffuseIrradianceInOut,
    inout float3 specularRadianceInOut
) {
    const float peakIrradiance = max(incidentIrradianceOverPiRgb.x,
                                     max(incidentIrradianceOverPiRgb.y, incidentIrradianceOverPiRgb.z));
    if (peakIrradiance <= 1.0e-7) {
        return;
    }
    const float geometricFacing = dot(geometricNormalUnit, lightDirectionUnit);
    const float geometricHorizonGate = smoothstep(-0.06, 0.06, geometricFacing);
    if (geometricHorizonGate <= 1.0e-5) {
        return;
    }
    const float rawNormalDotLight = saturate(dot(shadingNormalUnit, lightDirectionUnit));
    const float normalDotLight = rawNormalDotLight * geometricHorizonGate;
    const float analyticalMicroShadow = evaluateChanAnalyticalMicroShadow(rawNormalDotLight, cavityAmbientOcclusion);
    const float combinedMicroShadow = min(analyticalMicroShadow, externalHeightMicroShadow);
    const float fresnelLight =
        evaluateDielectricSchlickFresnel(normalDotLight, dielectricNormalReflectance) * specularCoherence;
    diffuseIrradianceInOut +=
        incidentIrradianceOverPiRgb * ((1.0 - fresnelLight) * normalDotLight * combinedMicroShadow);
    if (specularCoherence > 1.0e-4 && normalDotLight > 0.0) {
        const float effectiveLightMicrofacetAlpha = max(microfacetAlpha, minimumLightMicrofacetAlpha);
        const float specularFactor = evaluateDielectricMicrofacetSpecularFactor(
            shadingNormalUnit, viewDirectionUnit, lightDirectionUnit, effectiveLightMicrofacetAlpha,
            dielectricNormalReflectance);
        specularRadianceInOut += incidentIrradianceOverPiRgb *
                                 ((specularCoherence * atmosphericPi * multiScatterSpecularGain * combinedMicroShadow) *
                                  specularFactor * geometricHorizonGate);
    }
}

float3 evaluateDielectricSolidSurfaceRadiance(
    float3 surfaceAlbedoRgb, float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit,
    float4 surfaceOpticalChannels, float unresolvedMicroNormalVariance, float snowCrystalSparkle,
    float3 diffuseSkyAndBounceIrradianceRgb, float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPiRgb, SurfaceFlashlightLightSample flashlightSample,
    float cavityAmbientOcclusion = 1.0, float ambientOcclusionVisibility = 1.0, float directHeightMicroShadow = 1.0,
    bool usePreResolvedRoughness = false, float vegetationVelvetWeight = 0.0
) {
    const float baseRoughness = clamp(surfaceOpticalChannels.x, 0.08, 0.98);
    const float wetness = saturate(surfaceOpticalChannels.y);
    const float exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float snowIceCover = saturate(surfaceOpticalChannels.w);

    // Pre-resolved layered roughness preserves crisp micro-puddles (0.10) vs damp raised pebbles (0.46..0.56).
    float resolvedBaseRoughness = baseRoughness;
    if (!usePreResolvedRoughness) {
        const float strataRoughness = lerp(baseRoughness, min(baseRoughness, 0.62), exposedBedrockStrata * 0.40);
        resolvedBaseRoughness = clamp(lerp(strataRoughness, 0.14, wetness), 0.08, 0.98);
    }
    const float perceptualRoughness = clamp(
        sqrt(resolvedBaseRoughness * resolvedBaseRoughness + unresolvedMicroNormalVariance * (1.0 - 0.65 * wetness)),
        0.08, 0.98);
    const float microfacetAlpha = clamp(perceptualRoughness * perceptualRoughness, 0.015, 0.96);

    // Physical dielectric normal reflectance: dry rock [0.025..0.035], ice 0.0179 (n=1.309), water film 0.02037 (n=1.333).
    const float baseRockNormalReflectance = lerp(0.025, 0.035, exposedBedrockStrata);
    const float iceBlendedNormalReflectance = lerp(baseRockNormalReflectance, 0.0179, snowIceCover);
    const float dielectricNormalReflectance =
        lerp(iceBlendedNormalReflectance, liquidWaterNormalFresnelReflectance, wetness);

    // Micro-porosity coherence suppresses unphysical mirror glare on dusty matte rock/turf while keeping wet/ice/puddle GGX.
    const float specularCoherence = 1.0 - smoothstep(0.22, 0.85, perceptualRoughness);
    const float normalDotView = saturate(dot(shadingNormalUnit, viewDirectionUnit));
    const float directionalAlbedo = evaluateDielectricDirectionalAlbedo(normalDotView, perceptualRoughness);
    const float multiScatterSpecularGain = 1.0 + dielectricNormalReflectance * (1.0 / directionalAlbedo - 1.0);
    const float clampedCavityOcclusion = clamp(cavityAmbientOcclusion, 0.15, 1.0);
    const float clampedHeightMicroShadow = clamp(directHeightMicroShadow, 0.18, 1.0);

    float3 directDiffuseIrradiance = float3(0.0, 0.0, 0.0);
    float3 directSpecularRadiance = float3(0.0, 0.0, 0.0);
    accumulateDielectricSolidDirectLight(
        shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPiRgb,
        microfacetAlpha, 0.0, dielectricNormalReflectance, specularCoherence, clampedCavityOcclusion,
        clampedHeightMicroShadow, multiScatterSpecularGain, directDiffuseIrradiance, directSpecularRadiance);
    accumulateDielectricSolidDirectLight(
        shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, moonDirectionUnit, directMoonIrradianceOverPiRgb,
        microfacetAlpha, 0.0, dielectricNormalReflectance, specularCoherence, clampedCavityOcclusion, 1.0,
        multiScatterSpecularGain, directDiffuseIrradiance, directSpecularRadiance);
    if (flashlightSample.valid > 0.0) {
        accumulateDielectricSolidDirectLight(
            shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, flashlightSample.directionToLightUnit,
            flashlightSample.incidentIrradianceRgb, microfacetAlpha, 0.06, dielectricNormalReflectance,
            specularCoherence, clampedCavityOcclusion, 1.0, multiScatterSpecularGain, directDiffuseIrradiance,
            directSpecularRadiance);
    }

    // Physically-clamped microfacet sparkle glint on cold snow and glossy wet rock (wetness > 0.35) under direct sun.
    if ((snowIceCover > 0.01 || wetness > 0.35) && snowCrystalSparkle > 1.0e-4) {
        const float sunGeometricGate = smoothstep(0.0, 0.08, dot(geometricNormalUnit, sunDirectionUnit));
        const float3 sunHalfVector = viewDirectionUnit + sunDirectionUnit;
        const float halfLengthSquared = dot(sunHalfVector, sunHalfVector);
        if (sunGeometricGate > 0.0 && halfLengthSquared > 1.0e-8) {
            const float normalDotHalf = saturate(dot(shadingNormalUnit, sunHalfVector * rsqrt(halfLengthSquared)));
            const float glintEnvelope = usePreResolvedRoughness ? 1.0 : pow(normalDotHalf, 20.0);
            const float glintGain = usePreResolvedRoughness
                ? min(0.68 * snowCrystalSparkle, 0.85)
                : (0.32 * snowIceCover * snowCrystalSparkle * glintEnvelope);
            directSpecularRadiance +=
                directSolarIrradianceOverPiRgb * (glintGain * sunGeometricGate * clampedHeightMicroShadow);
        }
    }

    // Jimenez multi-bounce colored AO on sky/GI irradiance + Lagarde specular occlusion on sky-hemisphere Fresnel sheen.
    const float3 multiBounceAmbientOcclusion =
        evaluateMultiBounceAmbientOcclusion(ambientOcclusionVisibility, surfaceAlbedoRgb);
    const float specularOcclusion =
        (ambientOcclusionVisibility < 0.999 && (specularCoherence > 1.0e-4 || vegetationVelvetWeight > 1.0e-4))
            ? evaluateSpecularAmbientOcclusion(normalDotView, ambientOcclusionVisibility, perceptualRoughness)
            : 1.0;
    const float roughFresnelView =
        evaluateDielectricRoughFresnel(normalDotView, perceptualRoughness, dielectricNormalReflectance);
    const float smoothnessSquared = (1.0 - perceptualRoughness) * (1.0 - perceptualRoughness);
    const float skySheenWeight = roughFresnelView * smoothnessSquared *
                                 (0.20 + 0.80 * max(wetness, 0.45 * snowIceCover)) * specularCoherence *
                                 specularOcclusion;
    const float horizonGrazing = (1.0 - normalDotView) * (1.0 - normalDotView);
    const float3 skyReflectionRadiance = diffuseSkyAndBounceIrradianceRgb * (1.0 + 1.25 * horizonGrazing);
    const float3 snowAmbientTintRgb = lerp(float3(1.0, 1.0, 1.0), float3(0.88, 0.95, 1.08), snowIceCover * 0.60);

    // Subtle multi-scatter rough dielectric energy recovery + matte grazing foliage velvet scatter on turf blades.
    const float roughDiffuseRecovery =
        usePreResolvedRoughness ? (1.0 + 0.06 * perceptualRoughness * (1.0 - directionalAlbedo)) : 1.0;
    const float foliageVelvetBoost =
        saturate(vegetationVelvetWeight) * (1.0 - normalDotView) * horizonGrazing * 0.14 * specularOcclusion;
    const float3 occludedSkyIrradiance = diffuseSkyAndBounceIrradianceRgb * multiBounceAmbientOcclusion * snowAmbientTintRgb;
    const float3 diffuseRadiance = (1.0 - skySheenWeight) * surfaceAlbedoRgb * (roughDiffuseRecovery + foliageVelvetBoost) *
                                   (occludedSkyIrradiance + directDiffuseIrradiance);
    return diffuseRadiance + directSpecularRadiance + skySheenWeight * skyReflectionRadiance;
}

static const float3 clayGeometryLinearAlbedoRgb = float3(0.42, 0.42, 0.42);
static const float clayGeometryDielectricRoughness = 0.86;

// Neutral matte grey dielectric clay evaluation over pure geometric normals (zero textures, normal maps, or micro-bump).
float3 evaluateClayGeometrySolidSurfaceRadiance(
    float3 geometricNormalUnit, float3 viewDirectionUnit, float3 diffuseSkyAndBounceIrradianceRgb,
    float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPiRgb, SurfaceFlashlightLightSample flashlightSample,
    float ambientOcclusionVisibility
) {
    return evaluateDielectricSolidSurfaceRadiance(
        clayGeometryLinearAlbedoRgb, geometricNormalUnit, geometricNormalUnit, viewDirectionUnit,
        float4(clayGeometryDielectricRoughness, 0.0, 0.0, 0.0), 0.0, 0.0, diffuseSkyAndBounceIrradianceRgb,
        sunDirectionUnit, directSolarIrradianceOverPiRgb, moonDirectionUnit, directMoonIrradianceOverPiRgb,
        flashlightSample, 1.0, saturate(ambientOcclusionVisibility), 1.0, true, 0.0);
}
