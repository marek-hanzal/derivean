// Shared atmospheric scattering phase functions, optical-uniform unpacking, scale-height coupling, and conservative
// two-stream Eddington radiative-transfer helpers shared across sky, clouds, cirrus, plumes, and orbital globe.
// References: Henyey & Greenstein (1941); Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960);
// Eddington (1916); Meador & Weaver (1980); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "world/AtmosphericOpticalUniforms.slang"
#include "world/AtmosphericSpectralRayleigh.slang"

static const float atmosphereTopInScaleHeights = 12.0;

struct UnpackedAtmosphericOptics {
    float3 physicalRayleigh;
    float rayleighOpticalDepth550;
    float3 physicalMie;
    float3 physicalAbsorption;
    float3 physicalMieAndAbsorption;
    float mieAsymmetry;
    float multiScatterWeight;
    float mieScaleHeightRatio;
    float3 multiScatterTint;
    float3 lowerThermalRadiance;
    float groundFogExtinctionPerMeter;
    float3 groundFogAlbedo;
    float groundFogScaleHeightMeters;
    float groundFogVerticalOpticalDepth;
};

float atmosphericMieScaleHeightRatio(float multiScatterWeight) {
    return lerp(0.18, 0.55, saturate(multiScatterWeight));
}

UnpackedAtmosphericOptics unpackAtmosphericOptics(AtmosphericOpticalUniforms optics) {
    UnpackedAtmosphericOptics unpacked;
    unpacked.physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    unpacked.rayleighOpticalDepth550 = unpacked.physicalRayleigh.y;
    unpacked.physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    unpacked.physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    unpacked.physicalMieAndAbsorption = unpacked.physicalMie + unpacked.physicalAbsorption;
    unpacked.mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    unpacked.multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    unpacked.mieScaleHeightRatio = atmosphericMieScaleHeightRatio(unpacked.multiScatterWeight);
    unpacked.multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    unpacked.lowerThermalRadiance =
        max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    unpacked.groundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    unpacked.groundFogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0, 0.0, 0.0));
    unpacked.groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    unpacked.groundFogVerticalOpticalDepth =
        unpacked.groundFogExtinctionPerMeter * unpacked.groundFogScaleHeightMeters;
    return unpacked;
}

float3 resolveLowerThermalShortBands(AtmosphericOpticalUniforms optics, float3 lowerThermalRadiance) {
    const float3 thermalShort = max(optics.lowerBoundaryThermalSpectralShort.xyz, float3(0.0));
    const float3 thermalLong = max(optics.lowerBoundaryThermalSpectralLong.xyz, float3(0.0));
    const float3 maximumThermalBands = max(thermalShort, thermalLong);
    return max(maximumThermalBands.x, max(maximumThermalBands.y, maximumThermalBands.z)) > 1.0e-7
        ? thermalShort
        : interpolateRgbToShortBands(lowerThermalRadiance);
}

float3 resolveLowerThermalLongBands(AtmosphericOpticalUniforms optics, float3 lowerThermalRadiance) {
    const float3 thermalShort = max(optics.lowerBoundaryThermalSpectralShort.xyz, float3(0.0));
    const float3 thermalLong = max(optics.lowerBoundaryThermalSpectralLong.xyz, float3(0.0));
    const float3 maximumThermalBands = max(thermalShort, thermalLong);
    return max(maximumThermalBands.x, max(maximumThermalBands.y, maximumThermalBands.z)) > 1.0e-7
        ? thermalLong
        : interpolateRgbToLongBands(lowerThermalRadiance);
}

float evaluateRayleighPhase(float cosineScatteringAngle) {
    return (3.0 / (16.0 * atmosphericPi)) * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
}

float evaluateHenyeyGreensteinPhase(float cosineScatteringAngle, float asymmetryFactor) {
    const float asymmetrySquared = asymmetryFactor * asymmetryFactor;
    const float denominator = max(1.0 + asymmetrySquared - 2.0 * asymmetryFactor * cosineScatteringAngle, 1.0e-4);
    return (1.0 - asymmetrySquared) * atmosphericInverseFourPi / (denominator * sqrt(denominator));
}

float safeAtmosphericInverseHyperbolicSine(float value) {
    const float absoluteValue = abs(value);
    const float magnitude = log(absoluteValue + sqrt(absoluteValue * absoluteValue + 1.0));
    return value < 0.0 ? -magnitude : magnitude;
}

// Two-stream conservative Eddington downward diffuse transmission (Eddington 1916; Chandrasekhar 1960;
// Meador & Weaver 1980) evaluated natively across both 3-band CIE 1931 halves and projected to linear Rec.709 RGB.
float3 evaluateSpectralAtmosphericTopDownPenetrationRgb(
    UnpackedAtmosphericOptics unpackedOptics, float rayleighFraction, float mieFraction, float fogFraction,
    float effectiveSolarZenithCosine = 0.5
) {
    const float isotropicWeight = 1.0 - unpackedOptics.mieAsymmetry;
    const float rayleighFactor = unpackedOptics.rayleighOpticalDepth550 * rayleighFraction;
    const float mieFactor = isotropicWeight * mieFraction;
    const float fogTransport = unpackedOptics.groundFogVerticalOpticalDepth * (isotropicWeight * fogFraction);
    const float3 shortTransport =
        spectralRayleighCrossSectionShort * rayleighFactor +
        interpolateRgbToShortBands(unpackedOptics.physicalMie) * mieFactor + float3(fogTransport);
    const float3 longTransport =
        spectralRayleighCrossSectionLong * rayleighFactor +
        interpolateRgbToLongBands(unpackedOptics.physicalMie) * mieFactor + float3(fogTransport);
    const float3 shortPenetration =
        evaluateThreeBandTopDownPenetration(shortTransport, unpackedOptics.multiScatterWeight, effectiveSolarZenithCosine);
    const float3 longPenetration =
        evaluateThreeBandTopDownPenetration(longTransport, unpackedOptics.multiScatterWeight, effectiveSolarZenithCosine);
    return saturate(projectSpectralBandSixRadianceToRgb(shortPenetration, longPenetration));
}

float3 evaluateDenseTwilightWarmth(float solarZenithCosine, float multiScatterWeight) {
    return lerp(
        float3(1.0, 1.0, 1.0),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, solarZenithCosine)),
        multiScatterWeight
    );
}

float3 evaluateThermalSkyDomeAmbient(AtmosphericOpticalUniforms optics) {
    return max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
        (0.18 * saturate(optics.mieOpticalDepthAndMultiScatterWeight.w));
}
