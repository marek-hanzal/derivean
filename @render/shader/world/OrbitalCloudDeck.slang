// Orbital 3D planetary cloud deck evaluation with 1-tap terminator relief and radiative-transfer atmospheric
// inscatter partitioning above the cloud deck top.
// References: Bruneton & Neyret (2008); Chapman (1931) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/CloudMacroFieldCommon.slang"

// Zoom-adaptive planetary cloud deck with band-limited micro filaments, 1-tap sun bump relief & magma underglow.
OrbitalCloudDeckSample evaluateOrbitalGlobeCloudDeck(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float solarLuminosityScale, float eclipseVisibility,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, float surfacePixelAngleRadians = 0.003
) {
    OrbitalCloudDeckSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.opacity = 0.0;

    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudCoverageFade = smoothstep(0.0, 0.05, cloudCoverage);
    if (cloudCoverage <= 1.0e-4 || cloudCoverageFade <= 1.0e-5) {
        return result;
    }
    const float3 sheared = applyCloudCoriolisShear(surfaceNormalUnit);
    const float macroField = sampleCloudMacroField(sheared);
    const float orbitalDetail = evaluateCloudValueNoise3D(sheared * 92.0 + float3(4.1, 2.7, 8.9));
    // Band-limited zero-mean high-frequency filaments activate smoothly only during regional/deep orbital zoom,
    // conserving mean cloud coverage while replacing low-frequency blobs with crisp wisps.
    const float fineFilamentWeight = 1.0 - smoothstep(0.0006, 0.0018, surfacePixelAngleRadians);
    const float microFilamentWeight = 1.0 - smoothstep(0.00018, 0.00055, surfacePixelAngleRadians);
    float filamentOffset = 0.0;
    if (fineFilamentWeight > 1.0e-3) {
        filamentOffset +=
            fineFilamentWeight * 0.16 * (evaluateCloudValueNoise3D(sheared * 220.0 + float3(11.3, 6.1, 2.9)) - 0.5);
    }
    if (microFilamentWeight > 1.0e-3) {
        filamentOffset +=
            microFilamentWeight * 0.11 * (evaluateCloudValueNoise3D(sheared * 540.0 + float3(3.7, 15.2, 9.4)) - 0.5);
    }
    const float combinedField = saturate(0.78 * macroField + 0.22 * orbitalDetail + filamentOffset);
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
    const float rawDensity = saturate((combinedField - threshold) / max(1.0 - threshold, 0.12));
    if (rawDensity <= 0.005) {
        return result;
    }

    const float opacity = saturate(pow(rawDensity, 0.72) * lerp(0.68, 0.94, cloudCoverage) * cloudCoverageFade);
    const float sunZenith = dot(surfaceNormalUnit, sunDirectionUnit);
    const float horizonMask = smoothstep(-0.08, 0.10, sunZenith);
    // 1-tap sun-direction bump/self-shadow relief gives cloud tops crisp three-dimensional embossing near terminator.
    const float bumpStep = clamp(surfacePixelAngleRadians * 1.5, 0.00035, 0.0045);
    const float3 bumpedDirection = normalize(surfaceNormalUnit + sunDirectionUnit * bumpStep);
    const float bumpedField = sampleCloudMacroField(applyCloudCoriolisShear(bumpedDirection));
    const float bumpRelief = clamp(1.0 + 1.6 * (macroField - bumpedField), 0.55, 1.30);

    const float cloudAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.5 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudRadiusMeters = planetRadiusMeters + cloudAltitudeMeters;
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float cloudRayleighDensity = exp(-cloudAltitudeMeters / safeScaleHeightMeters);
    const float cloudMieDensity =
        exp(-cloudAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
    const float cloudFogDensity = exp(-cloudAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float3 sunTransmittance = (horizonMask > 0.0 && solarLuminosityScale > 0.0)
        ? atmosphericShellSunTransmittance(
              surfaceNormalUnit * cloudRadiusMeters, cloudRadiusMeters * cloudRadiusMeters, cloudRayleighDensity,
              cloudMieDensity, sunDirectionUnit, solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters,
              safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio, unpackedOptics.physicalRayleigh,
              unpackedOptics.physicalMieAndAbsorption, true, unpackedOptics.groundFogExtinctionPerMeter,
              unpackedOptics.groundFogScaleHeightMeters, unpackedOptics.stratosphericOzoneColumnScale,
              unpackedOptics.stratosphericOzoneCenterAltitudeMeters, unpackedOptics.stratosphericOzoneHalfWidthMeters)
        : float3(0.0, 0.0, 0.0);

    const float3 cloudTopDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
        unpackedOptics, cloudRayleighDensity, cloudMieDensity, cloudFogDensity, max(sunZenith, 0.0)
    );
    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float diffuseVisibility = smoothstep(-0.14, 0.22, sunZenith) * eclipseVisibility;

    const float3 sunlitIrradiance =
        (0.92 * referenceSolarIrradianceOverPi) * horizonMask * saturate(sunZenith) * eclipseVisibility * bumpRelief *
            solarLuminosityScale * sunTransmittance +
        (unpackedOptics.multiScatterTint * cloudTopDownPenetration) *
            (0.18 * referenceSolarIrradianceOverPi * diffuseVisibility * solarLuminosityScale) +
        unpackedOptics.lowerThermalRadiance * (0.38 * (1.0 - 0.35 * opacity));

    result.radiance = cloudAlbedo * sunlitIrradiance;
    result.opacity = opacity;
    return result;
}

// Composites an orbital cloud deck into planetary surface + atmospheric inscatter radiance using analytic Chapman
// radiative-transfer partitioning so opaque clouds only mask atmospheric inscatter originating below cloud top.
float3 compositeOrbitalCloudsIntoAtmosphere(
    float3 surfaceRadiance, float3 atmosphereTransmittance, float3 atmosphereInscatter, float3 foregroundSolarVeil,
    OrbitalCloudDeckSample orbitalClouds, float3 surfaceNormalUnit, float3 viewDirectionUnit,
    float planetRadiusMeters, float densityScaleHeightMeters, AtmosphericOpticalUniforms optics
) {
    const float cloudTopAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.65 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float safePlanetRadiusMeters = max(planetRadiusMeters, 1.0);
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float mieScaleHeightMeters = safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio;
    const float aboveCloudRayleighFraction = exp(-cloudTopAltitudeMeters / safeScaleHeightMeters);
    const float aboveCloudMieFraction = exp(-cloudTopAltitudeMeters / mieScaleHeightMeters);
    const float viewZenithCosine = max(dot(surfaceNormalUnit, -viewDirectionUnit), 0.0);
    const float rayleighChapmanAirmass = rsqrt(
        viewZenithCosine * viewZenithCosine +
        (2.0 * safeScaleHeightMeters) / (atmosphericPi * safePlanetRadiusMeters)
    );
    const float mieChapmanAirmass = rsqrt(
        viewZenithCosine * viewZenithCosine +
        (2.0 * mieScaleHeightMeters) / (atmosphericPi * safePlanetRadiusMeters)
    );
    const float aboveCloudOzoneColumn = unpackedOptics.stratosphericOzoneColumnScale > 1.0e-7 &&
        unpackedOptics.stratosphericOzoneHalfWidthMeters > 1.0
        ? (unpackedOptics.stratosphericOzoneColumnScale * evaluateStratosphericOzoneSlantColumn(
               cloudTopAltitudeMeters, viewZenithCosine, safePlanetRadiusMeters,
               atmosphereTopInScaleHeights * safeScaleHeightMeters,
               unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
               unpackedOptics.stratosphericOzoneHalfWidthMeters))
        : 0.0;
    const float totalOzoneColumn = unpackedOptics.stratosphericOzoneColumnScale > 1.0e-7 &&
        unpackedOptics.stratosphericOzoneHalfWidthMeters > 1.0
        ? (unpackedOptics.stratosphericOzoneColumnScale * evaluateStratosphericOzoneSlantColumn(
               0.0, viewZenithCosine, safePlanetRadiusMeters, atmosphereTopInScaleHeights * safeScaleHeightMeters,
               unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
               unpackedOptics.stratosphericOzoneHalfWidthMeters))
        : 0.0;
    const float3 transmittanceAboveCloudAnalytic = evaluateSpectralPositiveTransmittanceRgb(
        rayleighChapmanAirmass * aboveCloudRayleighFraction, mieChapmanAirmass * aboveCloudMieFraction, 0.0,
        unpackedOptics.rayleighOpticalDepth550, unpackedOptics.physicalMieAndAbsorption, aboveCloudOzoneColumn
    );
    const float3 totalColumnTransmittanceAnalytic = evaluateSpectralPositiveTransmittanceRgb(
        rayleighChapmanAirmass, mieChapmanAirmass, 0.0, unpackedOptics.rayleighOpticalDepth550,
        unpackedOptics.physicalMieAndAbsorption, totalOzoneColumn
    );
    const float3 estimatedTotalOpticalDepth =
        max(-log(max(totalColumnTransmittanceAnalytic, float3(1.0e-12))), float3(1.0e-12));
    const float3 opticalDepthAboveCloudAnalytic =
        -log(max(transmittanceAboveCloudAnalytic, float3(1.0e-12)));
    const float3 aboveCloudOpticalFraction = saturate(opticalDepthAboveCloudAnalytic / estimatedTotalOpticalDepth);
    const float3 opticalDepthAboveCloudRaymarched =
        -log(max(atmosphereTransmittance, float3(1.0e-12, 1.0e-12, 1.0e-12))) * aboveCloudOpticalFraction;
    const float3 raymarchTrustWeight = smoothstep(
        float3(1.0e-10, 1.0e-10, 1.0e-10), float3(1.0e-6, 1.0e-6, 1.0e-6), atmosphereTransmittance
    );
    const float3 transmittanceAboveCloud =
        lerp(transmittanceAboveCloudAnalytic, exp(-opticalDepthAboveCloudRaymarched), raymarchTrustWeight);

    const float3 totalScatterOpacity = float3(1.0, 1.0, 1.0) - atmosphereTransmittance;
    const float3 aboveCloudScatterOpacity = float3(1.0, 1.0, 1.0) - transmittanceAboveCloud;
    const float3 inscatterAboveCloudFraction = float3(
        totalScatterOpacity.x > 1.0e-4 ? saturate(aboveCloudScatterOpacity.x / totalScatterOpacity.x)
                                       : aboveCloudOpticalFraction.x,
        totalScatterOpacity.y > 1.0e-4 ? saturate(aboveCloudScatterOpacity.y / totalScatterOpacity.y)
                                       : aboveCloudOpticalFraction.y,
        totalScatterOpacity.z > 1.0e-4 ? saturate(aboveCloudScatterOpacity.z / totalScatterOpacity.z)
                                       : aboveCloudOpticalFraction.z
    );
    const float3 visibleAtmosphereInscatter =
        atmosphereInscatter *
        (float3(1.0, 1.0, 1.0) - orbitalClouds.opacity * (float3(1.0, 1.0, 1.0) - inscatterAboveCloudFraction));
    return surfaceRadiance * (atmosphereTransmittance * (1.0 - orbitalClouds.opacity)) +
        orbitalClouds.radiance * (transmittanceAboveCloud * orbitalClouds.opacity) +
        visibleAtmosphereInscatter + foregroundSolarVeil;
}
