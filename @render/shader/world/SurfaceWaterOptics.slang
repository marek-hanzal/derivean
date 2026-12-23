// Physical dielectric liquid-water Fresnel sky-dome reflection and Cox-Munk / GGX microfacet specular glitter.
// References: Fresnel (1823); Schlick (1994); Cox & Munk (1954); Mobley (1994); Walter et al. (2007);
// Bruneton & Neyret (2008); Eddington (1916); Meador & Weaver (1980) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"

// Pure liquid water visible refractive index n = 1.333 -> normal incidence Fresnel F0 = ((n - 1) / (n + 1))^2.
static const float liquidWaterNormalFresnelReflectance = 0.02037;
// Cox & Munk (1954) open-ocean capillary / short-gravity mean-square slope variance sigma^2 ~ 0.02 -> alpha ~ 0.14.
static const float liquidWaterCapillaryRoughness = 0.14;

float evaluateWaterRoughFresnelReflectance(float normalDotView, float surfaceRoughness) {
    const float grazingReflectance = max(1.0 - surfaceRoughness, liquidWaterNormalFresnelReflectance);
    const float oneMinusCosine = 1.0 - saturate(normalDotView);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return liquidWaterNormalFresnelReflectance +
        (grazingReflectance - liquidWaterNormalFresnelReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

float3 evaluateWaterReflectedSkyRadiance(
    float3 surfacePointMeters, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float solarIrradianceScale, float solarEclipseVisibility, float horizonFraction,
    float3 directSunTransmittance, float planetRadiusMeters, float densityScaleHeightMeters,
    float atmospherePressureScale, float skyDomeOcclusionFactor, AtmosphericOpticalUniforms optics, bool daylightEnabled
) {
    if (atmospherePressureScale <= 0.0 || !daylightEnabled) {
        return float3(0.0, 0.0, 0.0);
    }
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float3 reflectedDirectionUnit = normalize(reflect(-viewDirectionUnit, surfaceNormalUnit));
    const float reflectedUpCosine = max(dot(reflectedDirectionUnit, radialUpUnit), 0.0);
    const float smoothReflectedUp = 0.5 * (reflectedUpCosine + sqrt(reflectedUpCosine * reflectedUpCosine + 0.02));
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float surfaceAltitudeMeters = max(0.0, length(surfacePointMeters) - planetRadiusMeters);
    const float surfaceRayleighDensity = exp(-surfaceAltitudeMeters / safeScaleHeightMeters);
    const float surfaceMieDensity =
        exp(-surfaceAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
    const float surfaceFogDensity = exp(-surfaceAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters);

    const float3 localRayleigh = unpackedOptics.physicalRayleigh * surfaceRayleighDensity;
    const float3 localMie = unpackedOptics.physicalMie * surfaceMieDensity;
    const float localFogOpticalDepth = unpackedOptics.groundFogVerticalOpticalDepth * surfaceFogDensity;
    const float3 totalExtinction =
        localRayleigh + unpackedOptics.physicalMieAndAbsorption * surfaceMieDensity + float3(localFogOpticalDepth);
    const float3 safeTotalExtinction = max(totalExtinction, float3(1.0e-6, 1.0e-6, 1.0e-6));
    const float3 singleScatterAlbedo =
        saturate((localRayleigh + localMie + unpackedOptics.groundFogAlbedo * localFogOpticalDepth) / safeTotalExtinction);
    const float3 skyColumnOpacity =
        float3(1.0, 1.0, 1.0) - exp(-totalExtinction * (1.0 / (reflectedUpCosine + 0.045)));

    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, solarZenithCosine) * solarEclipseVisibility;
    const float cosineReflectionToSun = clamp(dot(reflectedDirectionUnit, sunDirectionUnit), -1.0, 1.0);

    // Dense overcast Eddington & Chandrasekhar sky profile matching AtmosphericShellRaymarch.slang.
    const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothReflectedUp, unpackedOptics.multiScatterWeight);
    const float solarAureole = (0.32 + 0.28 * unpackedOptics.mieAsymmetry) *
        pow(max(1.0e-5, cosineReflectionToSun), lerp(4.0, 2.2, unpackedOptics.multiScatterWeight)) *
        smoothstep(-0.08, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float multiScatterScale = unpackedOptics.multiScatterWeight * 0.45 *
        (diffuseSolarVisibility * eddingtonGradient + solarAureole) * referenceSolarIrradianceOverPi;
    const float3 topDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
        unpackedOptics, surfaceRayleighDensity, surfaceMieDensity, surfaceFogDensity, max(solarZenithCosine, 0.0)
    );
    const float3 multiScatterSky = singleScatterAlbedo * unpackedOptics.multiScatterTint *
        evaluateDenseTwilightWarmth(solarZenithCosine, unpackedOptics.multiScatterWeight) * topDownPenetration *
        multiScatterScale;

    // Thin-atmosphere Rayleigh zenith-to-horizon limb brightening + golden-hour twilight afterglow.
    const float rayleighPhase = evaluateRayleighPhase(cosineReflectionToSun);
    const float cappedMiePhase = min(
        evaluateHenyeyGreensteinPhase(cosineReflectionToSun, unpackedOptics.mieAsymmetry), 1.5 * atmosphericInverseFourPi
    );
    const float3 singleScatterSky =
        ((localRayleigh * rayleighPhase + (localMie + unpackedOptics.groundFogAlbedo * localFogOpticalDepth) * cappedMiePhase) /
         safeTotalExtinction) *
        (directSunTransmittance * (horizonFraction * solarEclipseVisibility * referenceSolarIrradianceScale));

    const float twilightAfterglowWeight = (1.0 - unpackedOptics.multiScatterWeight) *
        smoothstep(-0.10, 0.06, solarZenithCosine) * (1.0 - smoothstep(0.04, 0.24, solarZenithCosine)) *
        solarEclipseVisibility;
    const float positiveSunAlignment = max(0.0, cosineReflectionToSun);
    const float3 twilightHorizonGlow = float3(1.0, 0.48, 0.16) *
        (0.18 * twilightAfterglowWeight * (0.25 + 0.75 * positiveSunAlignment * positiveSunAlignment) *
         (1.0 - 0.65 * reflectedUpCosine));
    const float3 cloudDeckDiffuseSky = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0)) *
        ((1.0 - unpackedOptics.multiScatterWeight) * saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z) * 0.16 *
         diffuseSolarVisibility * referenceSolarIrradianceOverPi);

    float3 reflectedSky = ((singleScatterSky + multiScatterSky + twilightHorizonGlow) * skyColumnOpacity +
                           cloudDeckDiffuseSky) * solarIrradianceScale;
    if (max(unpackedOptics.lowerThermalRadiance.x,
            max(unpackedOptics.lowerThermalRadiance.y, unpackedOptics.lowerThermalRadiance.z)) > 1.0e-5) {
        const float thermalScale = 0.45 * lerp(1.0, 1.22 - 0.64 * smoothReflectedUp, unpackedOptics.multiScatterWeight);
        reflectedSky += singleScatterAlbedo * unpackedOptics.lowerThermalRadiance * (thermalScale * skyColumnOpacity);
    }
    return reflectedSky * saturate(skyDomeOcclusionFactor);
}

float evaluateWaterMicrofacetGlintFactor(
    float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit, float surfaceRoughness
) {
    const float normalDotLight = dot(surfaceNormalUnit, lightDirectionUnit);
    const float3 halfVector = viewDirectionUnit + lightDirectionUnit;
    const float halfLengthSquared = dot(halfVector, halfVector);
    if (normalDotLight <= 0.0 || halfLengthSquared <= 1.0e-8) {
        return 0.0;
    }
    const float3 halfVectorUnit = halfVector * rsqrt(halfLengthSquared);
    const float normalDotView = max(dot(surfaceNormalUnit, viewDirectionUnit), 0.02);
    const float normalDotHalf = saturate(dot(surfaceNormalUnit, halfVectorUnit));
    const float viewDotHalf = saturate(dot(viewDirectionUnit, halfVectorUnit));

    // Energy-conserving isotropic GGX microfacet NDF and height-correlated Smith visibility (Walter et al. 2007).
    const float roughnessSquared = surfaceRoughness * surfaceRoughness;
    const float distributionDenominator = normalDotHalf * normalDotHalf * (roughnessSquared - 1.0) + 1.0;
    const float normalDistribution =
        roughnessSquared / (atmosphericPi * max(distributionDenominator * distributionDenominator, 1.0e-7));
    const float viewSlopeTerm =
        normalDotLight * sqrt(normalDotView * normalDotView * (1.0 - roughnessSquared) + roughnessSquared);
    const float lightSlopeTerm =
        normalDotView * sqrt(normalDotLight * normalDotLight * (1.0 - roughnessSquared) + roughnessSquared);
    const float visibilityTerm = 0.5 / max(viewSlopeTerm + lightSlopeTerm, 1.0e-6);
    const float oneMinusViewDotHalf = 1.0 - viewDotHalf;
    const float oneMinusSquared = oneMinusViewDotHalf * oneMinusViewDotHalf;
    const float fresnelTerm = liquidWaterNormalFresnelReflectance +
        (1.0 - liquidWaterNormalFresnelReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusViewDotHalf);
    return normalDistribution * visibilityTerm * fresnelTerm * normalDotLight;
}

float3 evaluateWaterDirectSpecularGlint(
    float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float3 directSunTransmittance,
    float directSolarScale, float3 moonDirection, float directLunarScale, float3 directLunarTint,
    AtmosphericOpticalUniforms optics, float atmospherePressureScale, bool daylightEnabled
) {
    if (!daylightEnabled) {
        return float3(0.0, 0.0, 0.0);
    }
    float3 specularGlint = float3(0.0, 0.0, 0.0);
    if (directSolarScale > 0.0) {
        specularGlint += directSunTransmittance *
            (referenceSolarIrradianceScale * directSolarScale *
             evaluateWaterMicrofacetGlintFactor(surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit,
                                                liquidWaterCapillaryRoughness));
    }
    if (directLunarScale > 1.0e-5) {
        const float lunarOvercastTransmission = atmospherePressureScale > 0.0
            ? (1.0 - smoothstep(0.35, 0.85, saturate(optics.mieOpticalDepthAndMultiScatterWeight.w)))
            : 1.0;
        specularGlint += directLunarTint *
            (atmosphericPi * directLunarScale * lunarOvercastTransmission *
             evaluateWaterMicrofacetGlintFactor(surfaceNormalUnit, viewDirectionUnit, normalize(moonDirection),
                                                liquidWaterCapillaryRoughness));
    }
    return specularGlint;
}
