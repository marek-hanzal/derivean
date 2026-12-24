// Unified extensible multi-light air-water interface bidirectional reflectance distribution function combining
// dielectric Fresnel transmission/reflection, Toksvig distance-preserving capillary roughness, GGX/Smith microfacet
// specular glints for arbitrary directional/spot light sources (Sun, Moon, handheld flashlight, or future local lights),
// and an environment-dome reflection slot supporting sunlit/moonlit sky plus future emissive sky phenomena (aurora).
// References: Fresnel (1823); Schlick (1994); Cox & Munk (1954); Mobley (1994); Elfouhaily et al. (1997);
// Perlin (2002); Toksvig (2005); Walter et al. (2007); Jarzynski & Olano (2020) (docs/credits.md).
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

float evaluateWaterMicrofacetGlintFactor(float3 surfaceNormalUnit, float3 viewDirectionUnit,
                                         float3 lightDirectionUnit, float surfaceRoughness) {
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

void accumulateWaterDirectionalLight(inout WaterSurfaceLightAccumulator accumulator, WaterDirectionalLight light,
                                     float3 surfaceNormalUnit, float3 viewDirectionUnit, float effectiveRoughness) {
    const float peakIrradiance = max(light.incidentIrradianceOverPiRgb.x,
                                     max(light.incidentIrradianceOverPiRgb.y, light.incidentIrradianceOverPiRgb.z));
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

    const float lightRoughness = clamp(max(effectiveRoughness, light.minimumRoughness),
                                       minimumWaterEffectiveRoughness, maximumWaterEffectiveRoughness);
    const float glintFactor = evaluateWaterMicrofacetGlintFactor(
        surfaceNormalUnit, viewDirectionUnit, light.directionToLightUnit, lightRoughness);
    // Exact radiometric identity: incidentIrradianceOverPiRgb = E / pi -> physical collimated irradiance E = pi * (E / pi).
    accumulator.directSpecularRadianceRgb += light.incidentIrradianceOverPiRgb * (atmosphericPi * glintFactor);
}

float3 evaluateWaterSurfaceRadiance(float3 subsurfaceAlbedoRgb, float3 surfaceNormalUnit, float3 viewDirectionUnit,
                                    float effectiveRoughness, WaterEnvironmentDome environmentDome,
                                    WaterSurfaceLightAccumulator directLights) {
    const float fresnelView =
        evaluateWaterRoughFresnelReflectance(dot(surfaceNormalUnit, viewDirectionUnit), effectiveRoughness);
    const float3 subsurfaceRadianceRgb = (1.0 - fresnelView) * subsurfaceAlbedoRgb *
        (environmentDome.skyDomeDiffuseIrradianceRgb + directLights.transmittedSubsurfaceIrradianceRgb);
    const float3 reflectedEnvironmentRadianceRgb = fresnelView *
        (environmentDome.skyDomeReflectionRadianceRgb + environmentDome.emissiveSkyPhenomenaRadianceRgb);
    return subsurfaceRadianceRgb + reflectedEnvironmentRadianceRgb + directLights.directSpecularRadianceRgb;
}

static const float2 microCapillaryUnitGradients[16] = {
    float2(1.0000000, 0.0000000), float2(0.9238795, 0.3826834), float2(0.7071068, 0.7071068), float2(0.3826834, 0.9238795),
    float2(0.0000000, 1.0000000), float2(-0.3826834, 0.9238795), float2(-0.7071068, 0.7071068), float2(-0.9238795, 0.3826834),
    float2(-1.0000000, 0.0000000), float2(-0.9238795, -0.3826834), float2(-0.7071068, -0.7071068), float2(-0.3826834, -0.9238795),
    float2(0.0000000, -1.0000000), float2(0.3826834, -0.9238795), float2(0.7071068, -0.7071068), float2(0.9238795, -0.3826834),
};

// Jarzynski & Olano (2020) PCG2D integer hash selecting an isotropic 16-direction unit gradient (zero trig calls).
float2 sampleMicroCapillaryUnitGradient(uint2 latticeCell) {
    uint2 hashState = latticeCell * 1664525u + 1013904223u;
    hashState.x += hashState.y * 1664525u;
    hashState.y += hashState.x * 1664525u;
    hashState ^= hashState >> 16u;
    hashState.x += hashState.y * 1664525u;
    hashState.y += hashState.x * 1664525u;
    hashState ^= hashState >> 16u;
    return microCapillaryUnitGradients[hashState.x & 15u];
}

// Analytical derivative of C2-continuous Perlin (2002) 2D quintic gradient noise (RMS ||grad N|| = 0.883306).
float2 evaluateQuinticGradientNoiseDerivative(uint2 baseCell, float2 cellOffset, uint latticeMask) {
    const float2 offsetFloor = floor(cellOffset);
    const uint2 cellOrigin = baseCell + asuint(int2(offsetFloor));
    const float2 localFraction = cellOffset - offsetFloor;
    const uint2 maskVector = uint2(latticeMask, latticeMask);
    const float2 gradientLowLow = sampleMicroCapillaryUnitGradient(cellOrigin & maskVector);
    const float2 gradientHighLow = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(1u, 0u)) & maskVector);
    const float2 gradientLowHigh = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(0u, 1u)) & maskVector);
    const float2 gradientHighHigh = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(1u, 1u)) & maskVector);
    const float dotLowLow = dot(gradientLowLow, localFraction);
    const float dotHighLow = dot(gradientHighLow, localFraction - float2(1.0, 0.0));
    const float dotLowHigh = dot(gradientLowHigh, localFraction - float2(0.0, 1.0));
    const float dotHighHigh = dot(gradientHighHigh, localFraction - float2(1.0, 1.0));
    const float2 fadeWeights = localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float2 fadeDerivatives = 30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);
    const float2 blendedGradient = lerp(lerp(gradientLowLow, gradientHighLow, fadeWeights.x),
                                        lerp(gradientLowHigh, gradientHighHigh, fadeWeights.x), fadeWeights.y);
    const float bilinearCrossTerm = dotLowLow - dotHighLow - dotLowHigh + dotHighHigh;
    return blendedGradient + fadeDerivatives * float2((dotHighLow - dotLowLow) + fadeWeights.y * bilinearCrossTerm,
                                                      (dotLowHigh - dotLowLow) + fadeWeights.x * bilinearCrossTerm);
}

// Non-periodic rebase-invariant 2-octave 2D quintic gradient noise micro-capillary wavelets (~0.235 m and 37-deg
// rotated ~0.107 m, Cox & Munk 1954 clean-water RMS slope 0.046 rad, variance 0.002116, zero trig/texture fetches)
// fading cleanly into Toksvig unresolved roughness across 6..24 m to prevent grazing reflection moire.
void applySubVoxelAtmosphericMicroCapillaryWavelets(
    uint2 originCells, float2 localChartMeters, float metersPerCell, float elapsedSeconds, float eyeDistanceMeters,
    float atmospherePressureScale, float shorelineContactOcclusion, float3 radialUpUnit, float3 viewDirectionUnit,
    inout float3 waterNormalUnitInOut, inout float unresolvedSlopeVarianceInOut) {
    const float microCapillaryGate =
        smoothstep(0.0, 0.15, atmospherePressureScale) * (1.0 - 0.50 * saturate(shorelineContactOcclusion));
    if (microCapillaryGate <= 1.0e-4) {
        return;
    }
    const float resolveWeight = 1.0 - smoothstep(6.0, 24.0, eyeDistanceMeters);
    const float gatedTotalVariance = 0.002116 * (microCapillaryGate * microCapillaryGate);
    unresolvedSlopeVarianceInOut += gatedTotalVariance * max(1.0 - resolveWeight * resolveWeight, 0.0);
    if (resolveWeight <= 1.0e-4) {
        return;
    }
    const float safeMetersPerCell = max(metersPerCell, 1.0e-4);
    const float2 localVoxelCells = localChartMeters / safeMetersPerCell;
    const float2 localVoxelFloor = floor(localVoxelCells);
    const float2 localVoxelFraction = localVoxelCells - localVoxelFloor;
    const uint2 globalVoxelCell = originCells + asuint(int2(localVoxelFloor));
    const float wrappedElapsedSeconds = elapsedSeconds - floor(elapsedSeconds * (1.0 / 16384.0)) * 16384.0;

    // Octave 1 (~0.235 m = 16/17 voxel): exact dyadic split stays bit-identical across uint32 chart rebases.
    const uint2 primaryQuotient = globalVoxelCell >> 4u;
    const uint2 primaryRemainder = globalVoxelCell & 15u;
    const float2 primaryAdvection = float2(0.84, 0.54) * (wrappedElapsedSeconds * (0.16 * 17.0 / (16.0 * safeMetersPerCell)));
    const float2 primaryAdvectionFloor = floor(primaryAdvection);
    const uint2 primaryBaseCell = primaryQuotient * 17u + ((primaryRemainder * 17u) >> 4u) - asuint(int2(primaryAdvectionFloor));
    const float2 primaryOffset = float2((primaryRemainder * 17u) & 15u) * (1.0 / 16.0) +
        localVoxelFraction * (17.0 / 16.0) - (primaryAdvection - primaryAdvectionFloor);
    const float2 primaryDerivative = evaluateQuinticGradientNoiseDerivative(primaryBaseCell, primaryOffset, 0x0FFFFFFFu);

    // Octave 2 (~0.107 m, rotated ~37 deg by exact Pythagorean (4/5, -3/5; 3/5, 4/5)): exact 1/32 dyadic split.
    const uint2 secondaryQuotient = globalVoxelCell >> 5u;
    const uint2 secondaryRemainder = globalVoxelCell & 31u;
    const uint secondaryBiasedEast = uint(60 * int(secondaryRemainder.x) - 45 * int(secondaryRemainder.y) + 1408);
    const uint secondarySouthValue = 45u * secondaryRemainder.x + 60u * secondaryRemainder.y;
    const float2 secondaryAdvection = float2(-0.882, 0.476) * (wrappedElapsedSeconds * (0.11 * 75.0 / (32.0 * safeMetersPerCell)));
    const float2 secondaryAdvectionFloor = floor(secondaryAdvection);
    const uint2 secondaryBaseCell = uint2(60u * secondaryQuotient.x - 45u * secondaryQuotient.y + ((secondaryBiasedEast >> 5u) - 44u),
        45u * secondaryQuotient.x + 60u * secondaryQuotient.y + (secondarySouthValue >> 5u)) + uint2(17389u, 42193u) - asuint(int2(secondaryAdvectionFloor));
    const float2 secondaryOffset = float2(secondaryBiasedEast & 31u, secondarySouthValue & 31u) * (1.0 / 32.0) +
        float2(60.0 * localVoxelFraction.x - 45.0 * localVoxelFraction.y, 45.0 * localVoxelFraction.x + 60.0 * localVoxelFraction.y) * (1.0 / 32.0) -
        (secondaryAdvection - secondaryAdvectionFloor);
    const float2 secondaryRotatedDerivative = evaluateQuinticGradientNoiseDerivative(secondaryBaseCell, secondaryOffset, 0x07FFFFFFu);
    const float2 secondaryDerivative = float2(0.80 * secondaryRotatedDerivative.x + 0.60 * secondaryRotatedDerivative.y,
                                              -0.60 * secondaryRotatedDerivative.x + 0.80 * secondaryRotatedDerivative.y);

    const float2 microSlope = (primaryDerivative * 0.04166 + secondaryDerivative * 0.03125) * (microCapillaryGate * resolveWeight);
    const float3 tangentEastUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 tangentSouthUnit = normalize(cross(tangentEastUnit, radialUpUnit));
    float3 perturbedNormal = normalize(waterNormalUnitInOut - (microSlope.x * tangentEastUnit + microSlope.y * tangentSouthUnit));
    perturbedNormal = dot(perturbedNormal, radialUpUnit) < 0.25 ? normalize(lerp(perturbedNormal, radialUpUnit, 0.5)) : perturbedNormal;
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    waterNormalUnitInOut = normalDotView < 0.02
        ? normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView))
        : perturbedNormal;
}
