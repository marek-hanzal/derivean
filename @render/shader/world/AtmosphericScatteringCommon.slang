// Shared atmospheric scattering phase functions, optical-uniform unpacking, stratospheric ozone tent density,
// scale-height coupling, and conservative two-stream 8-band Eddington radiative-transfer helpers.
// References: Henyey & Greenstein (1941); Bruneton & Neyret (2008); Hillaire (2020); Burkholder & Talukdar (1994);
// Lee (2015); Lynch & Livingston (2001); Chandrasekhar (1960); Eddington (1916); Meador & Weaver (1980);
// ISO/CIE 11664-2:2022 (docs/credits.md).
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
    float stratosphericOzoneColumnScale;
    float stratosphericOzoneCenterAltitudeMeters;
    float stratosphericOzoneHalfWidthMeters;
    float upperAtmosphereEmissionScale;
};

float atmosphericMieScaleHeightRatio(float multiScatterWeight) {
    return lerp(0.18, 0.55, saturate(multiScatterWeight));
}

float evaluateStratosphericOzoneDensityPerMeter(
    float sampleAltitudeMeters, float ozoneLayerCenterAltitudeMeters, float ozoneLayerHalfWidthMeters
) {
    if (ozoneLayerHalfWidthMeters <= 1.0) {
        return 0.0;
    }
    const float tentWeight = max(
        0.0, 1.0 - abs(sampleAltitudeMeters - ozoneLayerCenterAltitudeMeters) / ozoneLayerHalfWidthMeters
    );
    return tentWeight / ozoneLayerHalfWidthMeters;
}

UnpackedAtmosphericOptics unpackAtmosphericOptics(AtmosphericOpticalUniforms optics) {
    UnpackedAtmosphericOptics unpacked;
    unpacked.physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    unpacked.rayleighOpticalDepth550 = unpacked.physicalRayleigh.y;
    unpacked.physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    unpacked.stratosphericOzoneColumnScale = max(optics.stratosphericOzoneAndUpperAtmosphere.x, 0.0);
    unpacked.stratosphericOzoneCenterAltitudeMeters = max(optics.stratosphericOzoneAndUpperAtmosphere.y, 0.0);
    unpacked.stratosphericOzoneHalfWidthMeters = max(optics.stratosphericOzoneAndUpperAtmosphere.z, 0.0);
    unpacked.upperAtmosphereEmissionScale = saturate(optics.stratosphericOzoneAndUpperAtmosphere.w);
    const float3 rawAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    // Separate tropospheric silicate mineral absorption from stratospheric Chappuis ozone (which is evaluated natively
    // across all 8 bands in the [10, 40] km stratospheric shell without double-counting in the troposphere).
    unpacked.physicalAbsorption = max(
        rawAbsorption - float3(0.024, 0.022, 0.0014) * unpacked.stratosphericOzoneColumnScale,
        float3(0.0, 0.0, 0.0)
    );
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

float4 resolveLowerThermalShortBands(AtmosphericOpticalUniforms optics, float3 lowerThermalRadiance) {
    const float4 thermalShort = max(optics.lowerBoundaryThermalSpectralShort, float4(0.0, 0.0, 0.0, 0.0));
    const float4 thermalLong = max(optics.lowerBoundaryThermalSpectralLong, float4(0.0, 0.0, 0.0, 0.0));
    const float4 maximumThermalBands = max(thermalShort, thermalLong);
    const float peakThermalBand = max(
        max(maximumThermalBands.x, maximumThermalBands.y), max(maximumThermalBands.z, maximumThermalBands.w)
    );
    return peakThermalBand > 1.0e-7 ? thermalShort : interpolateRgbToShortBands(lowerThermalRadiance);
}

float4 resolveLowerThermalLongBands(AtmosphericOpticalUniforms optics, float3 lowerThermalRadiance) {
    const float4 thermalShort = max(optics.lowerBoundaryThermalSpectralShort, float4(0.0, 0.0, 0.0, 0.0));
    const float4 thermalLong = max(optics.lowerBoundaryThermalSpectralLong, float4(0.0, 0.0, 0.0, 0.0));
    const float4 maximumThermalBands = max(thermalShort, thermalLong);
    const float peakThermalBand = max(
        max(maximumThermalBands.x, maximumThermalBands.y), max(maximumThermalBands.z, maximumThermalBands.w)
    );
    return peakThermalBand > 1.0e-7 ? thermalLong : interpolateRgbToLongBands(lowerThermalRadiance);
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
// Meador & Weaver 1980) evaluated natively across both 4-band CIE 1931 halves and projected to linear Rec.709 RGB.
float3 evaluateSpectralAtmosphericTopDownPenetrationRgb(
    UnpackedAtmosphericOptics unpackedOptics, float rayleighFraction, float mieFraction, float fogFraction,
    float effectiveSolarZenithCosine = 0.5
) {
    const float isotropicWeight = 1.0 - unpackedOptics.mieAsymmetry;
    const float rayleighFactor = unpackedOptics.rayleighOpticalDepth550 * rayleighFraction;
    const float mieFactor = isotropicWeight * mieFraction;
    const float fogTransport = unpackedOptics.groundFogVerticalOpticalDepth * (isotropicWeight * fogFraction);
    const float4 shortTransport =
        spectralRayleighCrossSectionShort * rayleighFactor +
        interpolateRgbToShortBands(unpackedOptics.physicalMie) * mieFactor +
        float4(fogTransport, fogTransport, fogTransport, fogTransport);
    const float4 longTransport =
        spectralRayleighCrossSectionLong * rayleighFactor +
        interpolateRgbToLongBands(unpackedOptics.physicalMie) * mieFactor +
        float4(fogTransport, fogTransport, fogTransport, fogTransport);
    const float4 shortPenetration =
        evaluateFourBandTopDownPenetration(shortTransport, unpackedOptics.multiScatterWeight, effectiveSolarZenithCosine);
    const float4 longPenetration =
        evaluateFourBandTopDownPenetration(longTransport, unpackedOptics.multiScatterWeight, effectiveSolarZenithCosine);
    return saturate(projectSpectralBandEightRadianceToRgb(shortPenetration, longPenetration));
}

float3 evaluateDenseTwilightWarmth(float solarZenithCosine, float multiScatterWeight) {
    return lerp(
        float3(1.0, 1.0, 1.0),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, solarZenithCosine)),
        multiScatterWeight
    );
}

// Spherical-shadow twilight multiple-scattering visibility (Lee 2015; Lynch & Livingston 2001; Hillaire 2020):
// in optically thin atmospheres during twilight, air inside the planet's geometric shadow cone lacks local direct
// sunlight and is illuminated only by downwelling light scattered from sunlit air above h_shadow ~ (R / 2) * delta^2,
// whose mass fraction decays exponentially as exp(-h_shadow / H). Strictly bit-identical for daytime (mu_s >= 0.12)
// and optically thick multi-scattering atmospheres (multiScatterWeight >= 0.65).
float evaluateTwilightDiffuseSolarVisibility(
    float sampleSolarZenith, float sampleHorizonCosine, float directSolarVisibility, float planetRadiusInScaleHeights,
    float multiScatterWeight, float lunarSolarVisibility
) {
    const float baseDiffuseVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith) * lunarSolarVisibility;
    const float opticallyThinWeight = 1.0 - smoothstep(0.25, 0.65, multiScatterWeight);
    const float twilightBlend = opticallyThinWeight * (1.0 - smoothstep(-0.02, 0.12, sampleSolarZenith));
    if (twilightBlend <= 1.0e-5) {
        return baseDiffuseVisibility;
    }
    const float shadowDepression = max(0.0, sampleHorizonCosine - sampleSolarZenith);
    const float shadowAltitudeInScaleHeights =
        0.5 * max(planetRadiusInScaleHeights, 1.0) * shadowDepression * shadowDepression;
    const float umbraAttenuation =
        (0.45 + 0.55 * saturate(directSolarVisibility)) * exp(-min(shadowAltitudeInScaleHeights, 12.0));
    return baseDiffuseVisibility * lerp(1.0, umbraAttenuation, twilightBlend);
}

// Effective grazing stratospheric Chappuis ozone slant column traversed by downwelling twilight multiple-scattered
// sky light (Lee 2015; Burkholder & Talukdar 1994). Strictly zero in daytime (mu_s >= 0.12) or ozone-free worlds.
float evaluateTwilightMultiScatterOzoneSlantColumn(
    float sampleSolarZenith, float stratosphericOzoneColumnScale
) {
    if (stratosphericOzoneColumnScale <= 1.0e-7) {
        return 0.0;
    }
    return stratosphericOzoneColumnScale * 20.0 * (1.0 - smoothstep(-0.02, 0.12, sampleSolarZenith));
}

float3 evaluateThermalSkyDomeAmbient(AtmosphericOpticalUniforms optics) {
    return max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
        (0.18 * saturate(optics.mieOpticalDepthAndMultiScatterWeight.w));
}
