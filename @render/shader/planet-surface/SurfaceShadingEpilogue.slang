// Shared surface atmospheric sky-dome lighting, aerial perspective compositing, and linear-HDR / AgX SDR display
// output resolve shared across PlanetSurface, DynamicSurfaceVoxel, and VolumetricPlume fragment shaders.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"

void evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
    float3 surfacePointMeters, float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float atmospherePressureScale, float solarAngularRadiusRadians,
    float solarIrradianceScale, float solarElevationFactor, float horizonSkyVisibility, float skyDomeOcclusionFactor,
    AtmosphericOpticalUniforms optics, bool daylightEnabled, out float3 directSunTransmittanceOut,
    out float3 atmosphericSkyDomeBoostOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    atmosphericSkyDomeBoostOut = float3(0.0, 0.0, 0.0);
    if (!daylightEnabled || atmospherePressureScale <= 0.0) {
        return;
    }
    float3 atmosphericSkyDomeTint = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericLighting(
        surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
        atmospherePressureScale, solarAngularRadiusRadians, optics, horizonSkyVisibility, directSunTransmittanceOut,
        atmosphericSkyDomeTint
    );
    const float3 thermalSkyDomeAmbient = evaluateThermalSkyDomeAmbient(optics) * skyDomeOcclusionFactor;
    atmosphericSkyDomeBoostOut =
        atmosphericSkyDomeTint * (optics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
                                  solarIrradianceScale * skyDomeOcclusionFactor) +
        thermalSkyDomeAmbient;
}

void evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
    Sampler2D directTransmittanceTexture, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfacePointMeters,
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters, float densityScaleHeightMeters,
    float atmospherePressureScale, float solarAngularRadiusRadians, float solarIrradianceScale,
    float solarElevationFactor, float horizonSkyVisibility, float skyDomeOcclusionFactor,
    AtmosphericOpticalUniforms optics, bool daylightEnabled, out float3 directSunTransmittanceOut,
    out float3 atmosphericSkyDomeBoostOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    atmosphericSkyDomeBoostOut = float3(0.0, 0.0, 0.0);
    if (!daylightEnabled || atmospherePressureScale <= 0.0) {
        return;
    }
    if (lookupUniforms.aerialRangeAndLookupFlags.w <= 0.5) {
        evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
            surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
            atmospherePressureScale, solarAngularRadiusRadians, solarIrradianceScale, solarElevationFactor,
            horizonSkyVisibility, skyDomeOcclusionFactor, optics, daylightEnabled, directSunTransmittanceOut,
            atmosphericSkyDomeBoostOut
        );
        return;
    }
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    const float solarZenithCosine = clamp(dot(surfacePointMeters / surfaceRadiusMeters, sunDirectionUnit), -1.0, 1.0);
    directSunTransmittanceOut = sampleAtmosphereDirectTransmittanceLookup(
        directTransmittanceTexture, surfaceAltitudeMeters, solarZenithCosine, planetRadiusMeters,
        densityScaleHeightMeters
    );
    const float3 atmosphericSkyDomeTint = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
        surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
        optics, horizonSkyVisibility, directSunTransmittanceOut, lookupUniforms.normalizedAfterglowAndReserved.xyz
    );
    const float3 thermalSkyDomeAmbient = evaluateThermalSkyDomeAmbient(optics) * skyDomeOcclusionFactor;
    atmosphericSkyDomeBoostOut =
        atmosphericSkyDomeTint * (optics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
                                  solarIrradianceScale * skyDomeOcclusionFactor) +
        thermalSkyDomeAmbient;
}

float3 evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
    Sampler2D directTransmittanceTexture, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfacePointMeters,
    float3 moonDirectionUnit, float planetRadiusMeters, float densityScaleHeightMeters, float atmospherePressureScale,
    AtmosphericOpticalUniforms optics, float3 lunarTintRgb, float directMoonVisibility, float lunarIrradianceScale,
    out float3 directMoonTransmittanceOut
) {
    directMoonTransmittanceOut = float3(1.0, 1.0, 1.0);
    if (directMoonVisibility <= 0.0 || lunarIrradianceScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    if (atmospherePressureScale > 0.0 && lookupUniforms.aerialRangeAndLookupFlags.w > 0.5) {
        const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
        const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
        const float lunarZenithCosine =
            clamp(dot(surfacePointMeters / surfaceRadiusMeters, moonDirectionUnit), -1.0, 1.0);
        directMoonTransmittanceOut = sampleAtmosphereDirectTransmittanceLookup(
            directTransmittanceTexture, surfaceAltitudeMeters, lunarZenithCosine, planetRadiusMeters,
            densityScaleHeightMeters
        );
    } else {
        directMoonTransmittanceOut = evaluateSurfaceAtmosphericDirectTransmittance(
            surfacePointMeters, moonDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
            atmospherePressureScale, 0.0085, optics
        );
    }
    return lunarTintRgb * directMoonTransmittanceOut * (directMoonVisibility * lunarIrradianceScale);
}

// Evaluates linear RGB lunar light chromaticity: cool silver-white moonlight outside eclipse, smoothly transitioning
// to coppery-red refracted terrestrial umbra during total lunar eclipse on atmospheric planets (strictly neutral on
// airless worlds where total eclipse irradiance drops to zero).
float3 evaluateSurfaceLunarLightTintRgb(float lunarEclipseUmbraDepth, float atmospherePressureScale) {
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    return lerp(float3(0.90, 0.94, 1.00), float3(1.00, 0.28, 0.08),
                saturate(lunarEclipseUmbraDepth) * atmosphericPresence);
}

float3 evaluateSurfaceDirectMoonIrradianceOverPi(
    float3 surfacePointMeters, float3 moonDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float atmospherePressureScale, AtmosphericOpticalUniforms optics,
    float3 lunarTintRgb, float directMoonVisibility, float lunarIrradianceScale
) {
    if (directMoonVisibility <= 0.0 || lunarIrradianceScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 directMoonTransmittance = evaluateSurfaceAtmosphericDirectTransmittance(
        surfacePointMeters, moonDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
        atmospherePressureScale, 0.0085, optics
    );
    return lunarTintRgb * directMoonTransmittance * (directMoonVisibility * lunarIrradianceScale);
}

float3 applySurfaceAtmosphericAerialPerspective(
    float3 surfaceRadiance, float3 surfacePointMeters, float3 observerPositionMeters, float3 sunDirectionUnit,
    float solarLuminosityScale, float planetRadiusMeters, float densityScaleHeightMeters, float atmospherePressureScale,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, EclipseGeometry eclipseGeometry,
    bool enableLunarEclipse, bool daylightEnabled
) {
    if (atmospherePressureScale <= 0.0 || !daylightEnabled) {
        return surfaceRadiance;
    }
    const float3 viewOffsetMeters = surfacePointMeters - observerPositionMeters;
    const float viewDistanceMeters = length(viewOffsetMeters);
    if (viewDistanceMeters <= 1.0e-3) {
        return surfaceRadiance;
    }
    float3 transmittance = float3(1.0, 1.0, 1.0);
    const float3 inscatter = evaluateAtmosphericShellRadiance(
        viewOffsetMeters / viewDistanceMeters, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
        planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, optics,
        transmittance, viewDistanceMeters, eclipseGeometry, enableLunarEclipse
    );
    return surfaceRadiance * transmittance + inscatter;
}

float3 applyPremultipliedAtmosphericAerialPerspective(
    float3 premultipliedRadiance, float alpha, float3 viewDirectionUnit, float opticalDistanceMeters,
    float3 observerPositionMeters, float3 sunDirectionUnit, float solarLuminosityScale, float planetRadiusMeters,
    float densityScaleHeightMeters, float atmospherePressureScale, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, EclipseGeometry eclipseGeometry, bool enableLunarEclipse, bool daylightEnabled
) {
    if (!daylightEnabled || atmospherePressureScale <= 0.0 || opticalDistanceMeters <= 1.0e-3) {
        return premultipliedRadiance;
    }
    if (alpha <= 1.0e-5 &&
        max(premultipliedRadiance.x, max(premultipliedRadiance.y, premultipliedRadiance.z)) <= 1.0e-6) {
        return premultipliedRadiance;
    }
    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    const float3 airInscatter = evaluateAtmosphericShellRadiance(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
        densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, optics, airTransmittance,
        opticalDistanceMeters, eclipseGeometry, enableLunarEclipse
    );
    return premultipliedRadiance * airTransmittance + alpha * airInscatter;
}

float4 resolveSurfaceDisplayOutput(
    float3 sceneRadiance, float alpha, float requestedExposure, bool linearHdrOutput,
    float voxelGridDarkeningWeight = 0.0
) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    if (linearHdrOutput) {
        float3 exposedRadiance = max(sceneRadiance * cameraExposure, float3(0.0, 0.0, 0.0));
        if (voxelGridDarkeningWeight > 0.0) {
            exposedRadiance *= 1.0 - 0.42 * voxelGridDarkeningWeight;
        }
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), alpha);
    }
    const float3 displayLinear = applyAgxToneMapping(sceneRadiance, cameraExposure);
    float3 color = encodeLinearToSrgb(displayLinear);
    if (voxelGridDarkeningWeight > 0.0) {
        color *= 1.0 - 0.22 * voxelGridDarkeningWeight;
    }
    return float4(color, alpha);
}
