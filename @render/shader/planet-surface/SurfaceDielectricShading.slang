// Energy-conserving dielectric GGX/Smith microfacet shading for solid planetary surfaces (dry matte rock, exposed
// stratified bedrock, wet coastal/riparian moisture films, and snowpack/glacial ice) without material-name branches.
// References: Fresnel (1823); Schlick (1994); Toksvig (2005); Walter et al. (2007) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceFlashlight.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "world/SurfaceWaterOptics.slang"

void accumulateDielectricSolidDirectLight(
    float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit,
    float3 incidentIrradianceOverPiRgb, float microfacetAlpha, float minimumLightMicrofacetAlpha,
    float dielectricNormalReflectance, float specularCoherence, inout float3 diffuseIrradianceInOut,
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
    const float normalDotLight = saturate(dot(shadingNormalUnit, lightDirectionUnit)) * geometricHorizonGate;
    const float fresnelLight =
        evaluateDielectricSchlickFresnel(normalDotLight, dielectricNormalReflectance) * specularCoherence;
    diffuseIrradianceInOut += incidentIrradianceOverPiRgb * ((1.0 - fresnelLight) * normalDotLight);
    if (specularCoherence > 1.0e-4 && normalDotLight > 0.0) {
        const float effectiveLightMicrofacetAlpha = max(microfacetAlpha, minimumLightMicrofacetAlpha);
        const float specularFactor = evaluateDielectricMicrofacetSpecularFactor(
            shadingNormalUnit, viewDirectionUnit, lightDirectionUnit, effectiveLightMicrofacetAlpha,
            dielectricNormalReflectance);
        specularRadianceInOut +=
            incidentIrradianceOverPiRgb * ((specularCoherence * atmosphericPi) * specularFactor * geometricHorizonGate);
    }
}

float3 evaluateDielectricSolidSurfaceRadiance(
    float3 surfaceAlbedoRgb, float3 shadingNormalUnit, float3 geometricNormalUnit, float3 viewDirectionUnit,
    float4 surfaceOpticalChannels, float unresolvedMicroNormalVariance, float snowCrystalSparkle,
    float3 diffuseSkyAndBounceIrradianceRgb, float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPiRgb, SurfaceFlashlightLightSample flashlightSample,
    bool daylightEnabled
) {
    const float baseRoughness = clamp(surfaceOpticalChannels.x, 0.08, 0.98);
    const float wetness = saturate(surfaceOpticalChannels.y);
    const float exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float snowIceCover = saturate(surfaceOpticalChannels.w);

    // Sheared crystalline strata slightly smooth exposed rock; moisture films smooth crevices toward water-film alpha.
    const float strataRoughness = lerp(baseRoughness, min(baseRoughness, 0.62), exposedBedrockStrata * 0.40);
    const float wetBlendedRoughness = clamp(lerp(strataRoughness, 0.14, wetness), 0.08, 0.98);
    const float perceptualRoughness = clamp(
        sqrt(wetBlendedRoughness * wetBlendedRoughness + unresolvedMicroNormalVariance * (1.0 - 0.65 * wetness)),
        0.08, 0.98);
    const float microfacetAlpha = clamp(perceptualRoughness * perceptualRoughness, 0.015, 0.96);

    // Physical dielectric normal reflectance: dry rock [0.025..0.035], ice 0.0179 (n=1.309), water film 0.02037 (n=1.333).
    const float baseRockNormalReflectance = lerp(0.025, 0.035, exposedBedrockStrata);
    const float iceBlendedNormalReflectance = lerp(baseRockNormalReflectance, 0.0179, snowIceCover);
    const float dielectricNormalReflectance =
        lerp(iceBlendedNormalReflectance, liquidWaterNormalFresnelReflectance, wetness);

    // Micro-porosity coherence suppresses unphysical single-scatter mirror glare on dry dusty matte rock (>= 0.85)
    // while retaining full energy-conserving dielectric GGX highlights on wet rock, ice, and smooth mineral faces.
    const float specularCoherence = smoothstep(0.85, 0.22, perceptualRoughness);

    float3 directDiffuseIrradiance = float3(0.0, 0.0, 0.0);
    float3 directSpecularRadiance = float3(0.0, 0.0, 0.0);
    if (daylightEnabled) {
        accumulateDielectricSolidDirectLight(
            shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPiRgb,
            microfacetAlpha, 0.0, dielectricNormalReflectance, specularCoherence, directDiffuseIrradiance,
            directSpecularRadiance);
        accumulateDielectricSolidDirectLight(
            shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, moonDirectionUnit, directMoonIrradianceOverPiRgb,
            microfacetAlpha, 0.0, dielectricNormalReflectance, specularCoherence, directDiffuseIrradiance,
            directSpecularRadiance);
    }
    if (flashlightSample.valid > 0.0) {
        accumulateDielectricSolidDirectLight(
            shadingNormalUnit, geometricNormalUnit, viewDirectionUnit, flashlightSample.directionToLightUnit,
            flashlightSample.incidentIrradianceRgb, microfacetAlpha, 0.06, dielectricNormalReflectance,
            specularCoherence, directDiffuseIrradiance, directSpecularRadiance);
    }

    // Subtle snow/ice crystalline forward-scatter micro-glint under direct sunlight (band-limited via snowCrystalSparkle).
    if (daylightEnabled && snowIceCover > 0.01 && snowCrystalSparkle > 1.0e-4) {
        const float sunGeometricGate = smoothstep(0.0, 0.08, dot(geometricNormalUnit, sunDirectionUnit));
        const float3 sunHalfVector = viewDirectionUnit + sunDirectionUnit;
        const float halfLengthSquared = dot(sunHalfVector, sunHalfVector);
        if (sunGeometricGate > 0.0 && halfLengthSquared > 1.0e-8) {
            const float normalDotHalf = saturate(dot(shadingNormalUnit, sunHalfVector * rsqrt(halfLengthSquared)));
            const float glintEnvelope = pow(normalDotHalf, 20.0);
            directSpecularRadiance += directSolarIrradianceOverPiRgb *
                                      (0.32 * snowIceCover * snowCrystalSparkle * glintEnvelope * sunGeometricGate);
        }
    }

    // Energy-conserving sky-hemisphere Fresnel sheen + cool-blue snow subsurface ambient scatter tint.
    const float normalDotView = saturate(dot(shadingNormalUnit, viewDirectionUnit));
    const float roughFresnelView =
        evaluateDielectricRoughFresnel(normalDotView, perceptualRoughness, dielectricNormalReflectance);
    const float smoothnessSquared = (1.0 - perceptualRoughness) * (1.0 - perceptualRoughness);
    const float skySheenWeight =
        roughFresnelView * smoothnessSquared * (0.20 + 0.80 * max(wetness, 0.45 * snowIceCover)) * specularCoherence;
    const float horizonGrazing = (1.0 - normalDotView) * (1.0 - normalDotView);
    const float3 skyReflectionRadiance = diffuseSkyAndBounceIrradianceRgb * (1.0 + 1.25 * horizonGrazing);
    const float3 snowAmbientTintRgb = lerp(float3(1.0, 1.0, 1.0), float3(0.88, 0.95, 1.08), snowIceCover * 0.60);

    const float3 diffuseRadiance = (1.0 - skySheenWeight) * surfaceAlbedoRgb *
                                   (diffuseSkyAndBounceIrradianceRgb * snowAmbientTintRgb + directDiffuseIrradiance);
    return diffuseRadiance + directSpecularRadiance + skySheenWeight * skyReflectionRadiance;
}
