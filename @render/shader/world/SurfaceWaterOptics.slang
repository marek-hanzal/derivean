// Unified extensible multi-light air-water interface bidirectional reflectance distribution function combining
// dielectric Fresnel transmission/reflection, Toksvig distance-preserving capillary roughness, GGX/Smith microfacet
// specular glints for arbitrary directional/spot light sources (Sun, Moon, handheld flashlight, or future local lights),
// and an environment-dome reflection slot supporting sunlit/moonlit sky plus future emissive sky phenomena (aurora).
// References: Fresnel (1823); Schlick (1994); Cox & Munk (1954); Mobley (1994); Elfouhaily et al. (1997);
// Perlin (2002); Toksvig (2005); Walter et al. (2007); Vlachos (2010); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

#include "world/DielectricMicrofacetOptics.slang"
#include "world/SurfaceWaterMicroCapillary.slang"
#include "world/SurfaceWaterSkyReflection.slang"

// Reference dielectric liquid normal-incidence Fresnel reflectance F0 = ((n - 1) / (n + 1))^2 for n = 1.333.
// Callers may override normalFresnelReflectance per fluid composition for arbitrary refractive indices.
static const float liquidWaterNormalFresnelReflectance = 0.02037;
// Crisp physical base capillary micro-roughness (resolved waves supply macro-slope variance; unresolved distance
// slope variance transfers smoothly into effective roughness via Toksvig 2005 / Elfouhaily et al. 1997).
static const float liquidWaterMicroRoughness = 0.055;
static const float minimumWaterEffectiveRoughness = 0.035;
static const float maximumWaterEffectiveRoughness = 0.45;

// Directional or local light sample in DeRivean's shared linear diffuse radiance convention (E / pi).
struct WaterDirectionalLight {
    float3 directionToLightUnit;
    float3 incidentIrradianceOverPiRgb;
    float minimumRoughness;
};

// Environment-dome illumination over the air-water interface, including an explicit emissive sky phenomena slot
// for future aurora, airglow, or arbitrary emissive sky domes without shader rewrites.
struct WaterEnvironmentDome {
    float3 skyDomeReflectionRadianceRgb;
    float3 skyDomeDiffuseIrradianceRgb;
    float3 emissiveSkyPhenomenaRadianceRgb;
};

struct WaterSurfaceLightAccumulator {
    float3 transmittedSubsurfaceIrradianceRgb;
    float3 directSpecularRadianceRgb;
};

WaterDirectionalLight makeWaterDirectionalLight(
    float3 directionToLightUnit, float3 incidentIrradianceOverPiRgb, float minimumRoughness) {
    WaterDirectionalLight light;
    light.directionToLightUnit = directionToLightUnit;
    light.incidentIrradianceOverPiRgb = incidentIrradianceOverPiRgb;
    light.minimumRoughness = minimumRoughness;
    return light;
}

WaterSurfaceLightAccumulator makeEmptyWaterSurfaceLightAccumulator() {
    WaterSurfaceLightAccumulator accumulator;
    accumulator.transmittedSubsurfaceIrradianceRgb = float3(0.0, 0.0, 0.0);
    accumulator.directSpecularRadianceRgb = float3(0.0, 0.0, 0.0);
    return accumulator;
}

// Toksvig (2005) slope-variance-to-roughness transfer preserving Cox & Munk (1954) / Elfouhaily et al. (1997)
// integrated glitter energy as geometric waves become sub-pixel with viewing distance.
float evaluateToksvigWaterRoughness(float baseMicroRoughness, float unresolvedSlopeVariance) {
    return clamp(sqrt(baseMicroRoughness * baseMicroRoughness + max(unresolvedSlopeVariance, 0.0)),
                 minimumWaterEffectiveRoughness, maximumWaterEffectiveRoughness);
}

float evaluateWaterDielectricFresnel(
    float cosineIncidence, float normalFresnelReflectance = liquidWaterNormalFresnelReflectance
) {
    return evaluateDielectricSchlickFresnel(cosineIncidence, normalFresnelReflectance);
}

float evaluateWaterRoughFresnelReflectance(
    float normalDotView, float surfaceRoughness, float normalFresnelReflectance = liquidWaterNormalFresnelReflectance
) {
    return evaluateDielectricRoughFresnel(normalDotView, surfaceRoughness, normalFresnelReflectance);
}

float evaluateWaterMicrofacetGlintFactor(
    float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit, float surfaceRoughness,
    float normalFresnelReflectance = liquidWaterNormalFresnelReflectance
) {
    return evaluateDielectricMicrofacetSpecularFactor(surfaceNormalUnit, viewDirectionUnit, lightDirectionUnit,
                                                      surfaceRoughness, normalFresnelReflectance);
}

void accumulateWaterDirectionalLight(
    inout WaterSurfaceLightAccumulator accumulator, WaterDirectionalLight light, float3 surfaceNormalUnit,
    float3 viewDirectionUnit, float effectiveRoughness,
    float normalFresnelReflectance = liquidWaterNormalFresnelReflectance
) {
    const float peakIrradiance = max(light.incidentIrradianceOverPiRgb.x,
                                     max(light.incidentIrradianceOverPiRgb.y, light.incidentIrradianceOverPiRgb.z));
    if (peakIrradiance <= 1.0e-7) {
        return;
    }
    const float normalDotLight = dot(surfaceNormalUnit, light.directionToLightUnit);
    if (normalDotLight <= 0.0) {
        return;
    }
    // Dielectric air-to-fluid entry Fresnel transmission (1 - F(N.L)) governs refracted subsurface irradiance
    // entering the fluid column (Mobley 1994 Ch. 4).
    const float fresnelAtLight = evaluateWaterDielectricFresnel(normalDotLight, normalFresnelReflectance);
    accumulator.transmittedSubsurfaceIrradianceRgb +=
        light.incidentIrradianceOverPiRgb * ((1.0 - fresnelAtLight) * normalDotLight);

    const float lightRoughness = clamp(max(effectiveRoughness, light.minimumRoughness),
                                       minimumWaterEffectiveRoughness, maximumWaterEffectiveRoughness);
    const float glintFactor = evaluateWaterMicrofacetGlintFactor(
        surfaceNormalUnit, viewDirectionUnit, light.directionToLightUnit, lightRoughness, normalFresnelReflectance);
    // Exact radiometric identity: incidentIrradianceOverPiRgb = E / pi -> physical collimated irradiance E = pi * (E / pi).
    accumulator.directSpecularRadianceRgb += light.incidentIrradianceOverPiRgb * (atmosphericPi * glintFactor);
}

float3 evaluateWaterSurfaceRadiance(
    float3 subsurfaceAlbedoRgb, float3 surfaceNormalUnit, float3 viewDirectionUnit, float effectiveRoughness,
    WaterEnvironmentDome environmentDome, WaterSurfaceLightAccumulator directLights,
    float normalFresnelReflectance = liquidWaterNormalFresnelReflectance
) {
    const float fresnelView = evaluateWaterRoughFresnelReflectance(
        dot(surfaceNormalUnit, viewDirectionUnit), effectiveRoughness, normalFresnelReflectance);
    const float3 subsurfaceRadianceRgb = (1.0 - fresnelView) * subsurfaceAlbedoRgb *
        (environmentDome.skyDomeDiffuseIrradianceRgb + directLights.transmittedSubsurfaceIrradianceRgb);
    const float3 reflectedEnvironmentRadianceRgb = fresnelView *
        (environmentDome.skyDomeReflectionRadianceRgb + environmentDome.emissiveSkyPhenomenaRadianceRgb);
    return subsurfaceRadianceRgb + reflectedEnvironmentRadianceRgb + directLights.directSpecularRadianceRgb;
}
