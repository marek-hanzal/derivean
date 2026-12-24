// Unified extensible multi-light air-water interface bidirectional reflectance distribution function combining
// dielectric Fresnel transmission/reflection, Toksvig distance-preserving capillary roughness, GGX/Smith microfacet
// specular glints for arbitrary directional/spot light sources (Sun, Moon, handheld flashlight, or future local lights),
// and an environment-dome reflection slot supporting sunlit/moonlit sky plus future emissive sky phenomena (aurora).
// References: Fresnel (1823); Schlick (1994); Cox & Munk (1954); Mobley (1994); Elfouhaily et al. (1997);
// Toksvig (2005); Walter et al. (2007) (docs/credits.md).
#pragma once

#include "world/SurfaceWaterSkyReflection.slang"

// Pure liquid water visible refractive index n = 1.333 -> normal incidence Fresnel F0 = ((n - 1) / (n + 1))^2.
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
    float3 directionToLightUnit, float3 incidentIrradianceOverPiRgb, float minimumRoughness
) {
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
    return clamp(
        sqrt(baseMicroRoughness * baseMicroRoughness + max(unresolvedSlopeVariance, 0.0)),
        minimumWaterEffectiveRoughness,
        maximumWaterEffectiveRoughness
    );
}

float evaluateWaterDielectricFresnel(float cosineIncidence) {
    const float oneMinusCosine = 1.0 - saturate(cosineIncidence);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return liquidWaterNormalFresnelReflectance +
        (1.0 - liquidWaterNormalFresnelReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

float evaluateWaterRoughFresnelReflectance(float normalDotView, float surfaceRoughness) {
    const float grazingReflectance = max(1.0 - surfaceRoughness, liquidWaterNormalFresnelReflectance);
    const float oneMinusCosine = 1.0 - saturate(normalDotView);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return liquidWaterNormalFresnelReflectance +
        (grazingReflectance - liquidWaterNormalFresnelReflectance) *
            (oneMinusSquared * oneMinusSquared * oneMinusCosine);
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

    // Energy-conserving isotropic GGX microfacet normal distribution function and height-correlated Smith visibility
    // (Walter et al. 2007).
    const float roughnessSquared = surfaceRoughness * surfaceRoughness;
    const float distributionDenominator = normalDotHalf * normalDotHalf * (roughnessSquared - 1.0) + 1.0;
    const float normalDistribution =
        roughnessSquared / (atmosphericPi * max(distributionDenominator * distributionDenominator, 1.0e-7));
    const float viewSlopeTerm =
        normalDotLight * sqrt(normalDotView * normalDotView * (1.0 - roughnessSquared) + roughnessSquared);
    const float lightSlopeTerm =
        normalDotView * sqrt(normalDotLight * normalDotLight * (1.0 - roughnessSquared) + roughnessSquared);
    const float visibilityTerm = 0.5 / max(viewSlopeTerm + lightSlopeTerm, 1.0e-6);
    const float fresnelTerm = evaluateWaterDielectricFresnel(viewDotHalf);
    return normalDistribution * visibilityTerm * fresnelTerm * normalDotLight;
}

void accumulateWaterDirectionalLight(
    inout WaterSurfaceLightAccumulator accumulator,
    WaterDirectionalLight light,
    float3 surfaceNormalUnit,
    float3 viewDirectionUnit,
    float effectiveRoughness
) {
    const float peakIrradiance = max(
        light.incidentIrradianceOverPiRgb.x,
        max(light.incidentIrradianceOverPiRgb.y, light.incidentIrradianceOverPiRgb.z)
    );
    if (peakIrradiance <= 1.0e-7) {
        return;
    }
    const float normalDotLight = dot(surfaceNormalUnit, light.directionToLightUnit);
    if (normalDotLight <= 0.0) {
        return;
    }
    // Dielectric air-to-water entry Fresnel transmission (1 - F(N.L)) governs refracted subsurface irradiance
    // entering the water column (Mobley 1994 Ch. 4).
    const float fresnelAtLight = evaluateWaterDielectricFresnel(normalDotLight);
    accumulator.transmittedSubsurfaceIrradianceRgb +=
        light.incidentIrradianceOverPiRgb * ((1.0 - fresnelAtLight) * normalDotLight);

    const float lightRoughness = clamp(
        max(effectiveRoughness, light.minimumRoughness),
        minimumWaterEffectiveRoughness,
        maximumWaterEffectiveRoughness
    );
    const float glintFactor = evaluateWaterMicrofacetGlintFactor(
        surfaceNormalUnit, viewDirectionUnit, light.directionToLightUnit, lightRoughness
    );
    // Exact radiometric identity: incidentIrradianceOverPiRgb = E / pi -> physical collimated irradiance E = pi * (E / pi).
    accumulator.directSpecularRadianceRgb += light.incidentIrradianceOverPiRgb * (atmosphericPi * glintFactor);
}

float3 evaluateWaterSurfaceRadiance(
    float3 subsurfaceAlbedoRgb,
    float3 surfaceNormalUnit,
    float3 viewDirectionUnit,
    float effectiveRoughness,
    WaterEnvironmentDome environmentDome,
    WaterSurfaceLightAccumulator directLights
) {
    const float fresnelView =
        evaluateWaterRoughFresnelReflectance(dot(surfaceNormalUnit, viewDirectionUnit), effectiveRoughness);
    const float3 subsurfaceRadianceRgb = (1.0 - fresnelView) * subsurfaceAlbedoRgb *
        (environmentDome.skyDomeDiffuseIrradianceRgb + directLights.transmittedSubsurfaceIrradianceRgb);
    const float3 reflectedEnvironmentRadianceRgb = fresnelView *
        (environmentDome.skyDomeReflectionRadianceRgb + environmentDome.emissiveSkyPhenomenaRadianceRgb);
    return subsurfaceRadianceRgb + reflectedEnvironmentRadianceRgb + directLights.directSpecularRadianceRgb;
}

float evaluateModularGridPhaseCycles(
    uint originCellCount, float localMeters, float cyclesPerMeter, float metersPerCell
) {
    const float cyclesPerCell = cyclesPerMeter * metersPerCell;
    return frac(
        frac(float(originCellCount & 255u) * cyclesPerCell) +
        frac(float((originCellCount >> 8u) & 255u) * frac(256.0 * cyclesPerCell)) +
        frac(float(originCellCount >> 16u) * frac(65536.0 * cyclesPerCell)) +
        localMeters * cyclesPerMeter
    );
}

// Physical sub-voxel atmospheric micro-capillary wavelets (wavelengths 0.22, 0.15, 0.105, 0.072 m < 0.25 m voxel,
// amplitude < 1.5 mm, dispersion omega = sqrt(g * k + (gamma / rho) * k^3) with gamma / rho = 7.28e-5 m^3/s^2).
// Produces Cox & Munk (1954) clean-water baseline slope RMS ~0.048 rad with rebase-invariant coordinates and
// zero texture fetches, transferring sub-pixel variance into Toksvig roughness past ~35..75 m.
void applySubVoxelAtmosphericMicroCapillaryWavelets(
    uint2 originCells, float2 localChartMeters, float metersPerCell, float elapsedSeconds, float eyeDistanceMeters,
    float atmospherePressureScale, float shorelineContactOcclusion, float3 radialUpUnit, float3 viewDirectionUnit,
    inout float3 waterNormalUnitInOut, inout float unresolvedSlopeVarianceInOut
) {
    const float microCapillaryGate =
        smoothstep(0.0, 0.15, atmospherePressureScale) * (1.0 - 0.50 * saturate(shorelineContactOcclusion));
    if (microCapillaryGate <= 1.0e-4) {
        return;
    }
    static const float4 waveletWavelengthsMeters = float4(0.22, 0.15, 0.105, 0.072);
    static const float4 waveletFrequenciesHertz = float4(2.6715916, 3.2466446, 3.9063601, 4.7856978);
    static const float4 waveletSlopeAmplitudes = float4(0.038, 0.035, 0.033, 0.029);
    static const float4 waveletPhaseOffsetsCycles = float4(0.17, 0.43, 0.71, 0.89);
    static const float2 waveletDirections[4] = {
        float2(0.9523336, 0.3050587), float2(0.3716625, 0.9283679),
        float2(-0.4874815, 0.8731333), float2(-0.9204501, 0.3908599),
    };
    const float4 resolveWeights = float4(
        1.0 - smoothstep(35.0, 75.0, eyeDistanceMeters), 1.0 - smoothstep(26.0, 58.0, eyeDistanceMeters),
        1.0 - smoothstep(18.0, 44.0, eyeDistanceMeters), 1.0 - smoothstep(12.0, 32.0, eyeDistanceMeters)
    );
    const float4 gatedSlopeAmplitudes = waveletSlopeAmplitudes * microCapillaryGate;
    const float4 componentVariances = 0.5 * gatedSlopeAmplitudes * gatedSlopeAmplitudes;
    unresolvedSlopeVarianceInOut +=
        dot(componentVariances, max(float4(1.0, 1.0, 1.0, 1.0) - resolveWeights * resolveWeights, 0.0));
    if (resolveWeights.x <= 1.0e-4) {
        return;
    }
    float2 microSlope = float2(0.0, 0.0);
    [unroll]
    for (int componentIndex = 0; componentIndex < 4; ++componentIndex) {
        const float resolveWeight = resolveWeights[componentIndex];
        if (resolveWeight <= 1.0e-4) {
            continue;
        }
        const float inverseWavelength = 1.0 / waveletWavelengthsMeters[componentIndex];
        const float2 direction = waveletDirections[componentIndex];
        const float phaseEast = evaluateModularGridPhaseCycles(
            originCells.x, localChartMeters.x, direction.x * inverseWavelength, metersPerCell);
        const float phaseSouth = evaluateModularGridPhaseCycles(
            originCells.y, localChartMeters.y, direction.y * inverseWavelength, metersPerCell);
        const float timeCycles = frac(elapsedSeconds * waveletFrequenciesHertz[componentIndex]);
        const float phaseRadians =
            (2.0 * atmosphericPi) * frac(phaseEast + phaseSouth - timeCycles + waveletPhaseOffsetsCycles[componentIndex]);
        microSlope += direction * (gatedSlopeAmplitudes[componentIndex] * resolveWeight * cos(phaseRadians));
    }
    const float3 tangentEastUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 tangentSouthUnit = normalize(cross(tangentEastUnit, radialUpUnit));
    float3 perturbedNormal =
        normalize(waterNormalUnitInOut - (microSlope.x * tangentEastUnit + microSlope.y * tangentSouthUnit));
    if (dot(perturbedNormal, radialUpUnit) < 0.25) {
        perturbedNormal = normalize(lerp(perturbedNormal, radialUpUnit, 0.5));
    }
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormal = normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView));
    }
    waterNormalUnitInOut = perturbedNormal;
}
