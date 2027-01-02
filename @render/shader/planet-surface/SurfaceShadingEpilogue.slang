// Shared surface atmospheric sky-dome lighting, aerial perspective compositing, and linear-HDR / AgX SDR display
// output resolve shared across PlanetSurface, DynamicSurfaceVoxel, and VolumetricPlume fragment shaders.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SkyAtmosphericShell.slang"

void evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
    float3 surfacePointMeters, float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float atmospherePressureScale, float solarAngularRadiusRadians,
    float solarIrradianceScale, float solarElevationFactor, float horizonSkyVisibility, float skyDomeOcclusionFactor,
    AtmosphericOpticalUniforms optics, out float3 directSunTransmittanceOut, out float3 atmosphericSkyDomeBoostOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    atmosphericSkyDomeBoostOut = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale <= 0.0) {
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
    Sampler2D<half4> directTransmittanceTexture, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfacePointMeters,
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters, float densityScaleHeightMeters,
    float atmospherePressureScale, float solarAngularRadiusRadians, float solarIrradianceScale,
    float solarElevationFactor, float horizonSkyVisibility, float skyDomeOcclusionFactor,
    AtmosphericOpticalUniforms optics, out float3 directSunTransmittanceOut, out float3 atmosphericSkyDomeBoostOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    atmosphericSkyDomeBoostOut = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale <= 0.0) {
        return;
    }
    if (lookupUniforms.aerialRangeAndLookupFlags.w <= 0.5) {
        evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
            surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
            atmospherePressureScale, solarAngularRadiusRadians, solarIrradianceScale, solarElevationFactor,
            horizonSkyVisibility, skyDomeOcclusionFactor, optics, directSunTransmittanceOut,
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
    Sampler2D<half4> directTransmittanceTexture, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfacePointMeters,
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

// Evaluates linear RGB lunar light chromaticity in native fp16 wave math: cool silver-white moonlight outside eclipse,
// smoothly transitioning to coppery-red refracted terrestrial umbra during total lunar eclipse on atmospheric planets.
float3 evaluateSurfaceLunarLightTintRgb(float lunarEclipseUmbraDepth, float atmospherePressureScale) {
    const half atmosphericPresence = half(smoothstep(0.0, 0.25, atmospherePressureScale));
    const half umbraBlend = half(saturate(lunarEclipseUmbraDepth)) * atmosphericPresence;
    return float3(lerp(half3(0.90h, 0.94h, 1.00h), half3(1.00h, 0.28h, 0.08h), umbraBlend));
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
    bool enableLunarEclipse
) {
    if (atmospherePressureScale <= 0.0) {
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
    const half3 safeSurfaceRadiance = clampLinearRadianceToSafeHalf3(surfaceRadiance);
    const half3 safeTransmittance = half3(saturate(transmittance));
    const half3 safeInscatter = clampLinearRadianceToSafeHalf3(inscatter);
    return float3(min(safeSurfaceRadiance * safeTransmittance + safeInscatter,
                      half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                            half(maximumSafeHalfFloatRadiance))));
}

void applyPremultipliedPlumeAtmosphericAerialPerspective(
    inout float3 premultipliedScatterRadiance, inout float3 additiveEmissionRadiance, float alpha,
    float3 viewDirectionUnit, float opticalDistanceMeters, float3 observerPositionMeters, float3 sunDirectionUnit,
    float solarLuminosityScale, float planetRadiusMeters, float densityScaleHeightMeters, float atmospherePressureScale,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, EclipseGeometry eclipseGeometry,
    bool enableLunarEclipse
) {
    if (atmospherePressureScale <= 0.0 || opticalDistanceMeters <= 1.0e-3) {
        return;
    }
    const float3 combinedRadiance = premultipliedScatterRadiance + additiveEmissionRadiance;
    if (alpha <= 1.0e-5 && max(combinedRadiance.x, max(combinedRadiance.y, combinedRadiance.z)) <= 1.0e-6) {
        return;
    }
    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    const float3 airInscatter = evaluateAtmosphericShellRadiance(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
        densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, optics, airTransmittance,
        opticalDistanceMeters, eclipseGeometry, enableLunarEclipse
    );
    const half3 safeScatter = clampLinearRadianceToSafeHalf3(premultipliedScatterRadiance);
    const half3 safeEmission = clampLinearRadianceToSafeHalf3(additiveEmissionRadiance);
    const half3 safeTransmittance = half3(saturate(airTransmittance));
    const half3 safeInscatter = clampLinearRadianceToSafeHalf3(airInscatter);
    const half clampedAlpha = half(saturate(alpha));
    const half3 maxSafeRadiance =
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
              half(maximumSafeHalfFloatRadiance));
    premultipliedScatterRadiance = float3(min(safeScatter * safeTransmittance + clampedAlpha * safeInscatter, maxSafeRadiance));
    additiveEmissionRadiance = float3(min(safeEmission * safeTransmittance, maxSafeRadiance));
}

float4 resolveSurfaceDisplayOutput(
    float3 sceneRadiance, float alpha, float requestedExposure, bool linearHdrOutput,
    float2 pixelCoordinates = float2(-1.0, -1.0)
) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    if (linearHdrOutput) {
        const half3 safeExposedRadiance = clampLinearRadianceToSafeHalf3(sceneRadiance * cameraExposure);
        return float4(float3(safeExposedRadiance), alpha);
    }
    const float3 displayLinear = applyAgxToneMapping(sceneRadiance, cameraExposure);
    const float3 color =
        pixelCoordinates.x >= 0.0 ? encodeLinearToDitheredSrgb(displayLinear, pixelCoordinates) : encodeLinearToSrgb(displayLinear);
    return float4(color, alpha);
}

// Encodes premultiplied volumetric scatter + additive emission cleanly in both linear HDR and SDR targets:
// linear HDR stays additive in physical radiance space; SDR unpremultiplies scatter before nonlinear AgX + sRGB
// encoding and re-multiplies by alpha so semi-transparent plume fringes never produce bright gamma halos.
float4 resolvePremultipliedPlumeDisplayOutput(
    float3 premultipliedScatterRadiance, float3 additiveEmissionRadiance, float alpha, float requestedExposure,
    bool linearHdrOutput
) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    const float clampedAlpha = saturate(alpha);
    if (linearHdrOutput) {
        const half3 safeExposedRadiance =
            clampLinearRadianceToSafeHalf3((premultipliedScatterRadiance + additiveEmissionRadiance) * cameraExposure);
        return float4(float3(safeExposedRadiance), clampedAlpha);
    }
    const float3 straightScatterRadiance =
        clampedAlpha > 1.0e-5 ? (premultipliedScatterRadiance / clampedAlpha) : float3(0.0, 0.0, 0.0);
    const float3 coveredColor =
        clampedAlpha > 1.0e-5
            ? (clampedAlpha * encodeLinearToSrgb(applyAgxToneMapping(straightScatterRadiance + additiveEmissionRadiance, cameraExposure)))
            : float3(0.0, 0.0, 0.0);
    const float3 unoccludedEmissionColor =
        max(additiveEmissionRadiance.x, max(additiveEmissionRadiance.y, additiveEmissionRadiance.z)) > 1.0e-6
            ? ((1.0 - clampedAlpha) * encodeLinearToSrgb(applyAgxToneMapping(additiveEmissionRadiance, cameraExposure)))
            : float3(0.0, 0.0, 0.0);
    return float4(saturate(coveredColor + unoccludedEmissionColor), clampedAlpha);
}
