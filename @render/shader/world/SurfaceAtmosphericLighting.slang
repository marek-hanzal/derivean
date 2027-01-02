// Directional warm-key/cool-fill hemispherical surface sky-dome lighting and direct solar Beer-Lambert transmittance.
// References: Bruneton & Neyret (2008); Chandrasekhar (1960); Eddington (1916); Meador & Weaver (1980) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"

// Evaluates two-scale-height Beer-Lambert spectral direct atmospheric transmittance (Rayleigh + Mie + gas/ozone
// absorption + ground fog) along an arbitrary upward celestial direction (Sun or Moon) from a surface point.
float3 evaluateSurfaceAtmosphericDirectTransmittance(
    float3 surfacePositionMeters, float3 lightDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float surfacePressureScale, float lightAngularRadiusRadians,
    AtmosphericOpticalUniforms optics
) {
    if (surfacePressureScale <= 0.0) {
        return float3(1.0, 1.0, 1.0);
    }
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float surfaceRadiusSquared = dot(surfacePositionMeters, surfacePositionMeters);
    const float surfaceRadiusMeters = sqrt(max(surfaceRadiusSquared, 1.0));
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    const float surfaceRayleighDensity = exp(-surfaceAltitudeMeters / safeScaleHeightMeters);
    const float surfaceMieDensity =
        exp(-surfaceAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    return atmosphericShellSunTransmittance(
        surfacePositionMeters, surfaceRadiusSquared, surfaceRayleighDensity, surfaceMieDensity, lightDirectionUnit,
        lightAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
        unpackedOptics.mieScaleHeightRatio, unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption,
        false, unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
        unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
        unpackedOptics.stratosphericOzoneHalfWidthMeters
    );
}

// Evaluates directional hemispherical sky-dome diffuse tint from an already-evaluated direct solar transmittance
// (shared cleanly between analytical quadrature callers and 256x64 direct transmittance lookup callers).
float3 evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
    float3 surfacePositionMeters, float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, AtmosphericOpticalUniforms optics, float horizonSkyVisibility,
    float3 directSunTransmittanceRgb, float3 precomputedNormalizedAfterglow = float3(-1.0, -1.0, -1.0)
) {
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float surfaceRadiusSquared = dot(surfacePositionMeters, surfacePositionMeters);
    const float surfaceRadiusMeters = sqrt(max(surfaceRadiusSquared, 1.0));
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    const float surfaceRayleighDensity = exp(-surfaceAltitudeMeters / safeScaleHeightMeters);
    const float surfaceMieDensity =
        exp(-surfaceAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
    const float surfaceFogDensity = exp(-surfaceAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters);

    const float3 surfaceUpUnit = surfacePositionMeters / surfaceRadiusMeters;
    const float solarZenithCosine = clamp(dot(surfaceUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float3 horizontalSunVector = sunDirectionUnit - surfaceUpUnit * solarZenithCosine;
    const float horizontalSunLength = length(horizontalSunVector);
    const float3 horizontalSunUnit =
        horizontalSunLength > 1.0e-5 ? (horizontalSunVector / horizontalSunLength) : sunDirectionUnit;
    // Hemispherical cosine alignment toward the sunset/sunrise horizon: 1.0 on sunward slopes, 0.5 on open flat
    // plains, and 0.0 on anti-solar cliff faces facing deep into twilight shadow.
    const float sunwardHemisphere = 0.5 + 0.5 * clamp(dot(surfaceNormalUnit, horizontalSunUnit), -1.0, 1.0);

    const float3 denseTwilightWarmth =
        evaluateDenseTwilightWarmth(solarZenithCosine, unpackedOptics.multiScatterWeight);
    const float3 topDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
        unpackedOptics, surfaceRayleighDensity, surfaceMieDensity, surfaceFogDensity, max(solarZenithCosine, 0.0)
    );

    // Two-lobe hemispherical twilight sky-dome irradiance on thin atmospheres: cool sapphire Rayleigh zenith/anti-solar
    // dome paired with a Beer-Lambert reddened golden-hour horizon lobe weighted by sunward hemisphere and horizon
    // visibility (deep crater bowls see only cool zenith; exposed rims and plains glow golden-peach).
    const float thinGoldenHourWeight =
        (1.0 - unpackedOptics.multiScatterWeight) * smoothstep(-0.07, 0.03, solarZenithCosine) *
        (1.0 - smoothstep(0.06, 0.34, solarZenithCosine));
    const float3 twilightCoolShift = lerp(
        float3(0.72, 0.86, 1.14), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.18, solarZenithCosine)
    );
    const float3 coolSkyFill = unpackedOptics.multiScatterTint *
        lerp(twilightCoolShift, float3(1.0, 1.0, 1.0), unpackedOptics.multiScatterWeight);

    const float directPeak =
        max(directSunTransmittanceRgb.x, max(directSunTransmittanceRgb.y, directSunTransmittanceRgb.z));
    float3 normalizedAfterglow = precomputedNormalizedAfterglow;
    if (normalizedAfterglow.x < 0.0) {
        const float3 afterglowChromaticity = evaluateSpectralSolarTransmittanceRgb(
            26.0, 0.0, 0.0, unpackedOptics.rayleighOpticalDepth550, float3(0.0, 0.0, 0.0),
            11.6 * unpackedOptics.stratosphericOzoneColumnScale
        );
        const float afterglowPeak =
            max(afterglowChromaticity.x, max(afterglowChromaticity.y, afterglowChromaticity.z));
        normalizedAfterglow =
            afterglowPeak > 1.0e-5 ? (afterglowChromaticity / afterglowPeak) : float3(1.0, 0.55, 0.25);
    }
    const float3 normalizedDirect = directSunTransmittanceRgb / max(directPeak, 1.0e-6);
    const float directChromaticityWeight = smoothstep(1.0e-3, 1.5e-2, directPeak);
    const float3 rawHorizonChromaticity = lerp(normalizedAfterglow, normalizedDirect, directChromaticityWeight);
    const float3 sunsetHorizonGlow = lerp(rawHorizonChromaticity, float3(1.0, 0.52, 0.16), 0.25);

    const float clampedHorizonVisibility = saturate(horizonSkyVisibility);
    const float zenithDimming = lerp(1.0, 0.45, thinGoldenHourWeight * sunwardHemisphere * clampedHorizonVisibility);
    const float horizonLobeGain = 1.65 * thinGoldenHourWeight * sunwardHemisphere * clampedHorizonVisibility;
    const float3 directionalSkyTint = coolSkyFill * zenithDimming + sunsetHorizonGlow * horizonLobeGain;
    return directionalSkyTint * topDownPenetration * denseTwilightWarmth;
}

// Evaluates two-scale-height Beer-Lambert spectral direct solar transmittance and directional hemispherical sky-dome
// diffuse tint at a surface point (exact (1,1,1)/(0,0,0) in vacuum; molten golden-orange key sun contrasted against
// cool Rayleigh twilight blue shadow fill on thin atmospheres, and warm Chandrasekhar-filtered amber under dense
// >20 bar overcast atmospheres).
void evaluateSurfaceAtmosphericLighting(
    float3 surfacePositionMeters, float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float surfacePressureScale, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, float horizonSkyVisibility,
    out float3 directSunTransmittanceOut, out float3 skyDomeTintOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    skyDomeTintOut = float3(0.0, 0.0, 0.0);
    if (surfacePressureScale <= 0.0) {
        return;
    }
    directSunTransmittanceOut = evaluateSurfaceAtmosphericDirectTransmittance(
        surfacePositionMeters, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
        surfacePressureScale, solarAngularRadiusRadians, optics
    );
    skyDomeTintOut = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
        surfacePositionMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
        optics, horizonSkyVisibility, directSunTransmittanceOut
    );
}
