// Authoritative volumetric 3D shadow visibility & scattering phase helpers for Yusov (SIGGRAPH 2013) Epipolar
// Sampling God Rays (crepuscular and twilight anticrepuscular shafts): single-tap Clipmap Virtual Shadow Map (VSM)
// lookup, compact 6-step SurfaceLightingClipmap horizon shadow march, exact spherical Earth-shadow disc mask, and
// spherical ray-cloud-shell intersection for grazing twilight cloud shafts (strictly <= 250 lines).
// References: Yusov (2013); Lee (2015); Lynch & Livingston (2001); Epic Games / Wright, Karis & Wihlidal (2021-2022);
// Losasso & Hoppe (2004); Max (1988) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"
#include "virtual-shadow-maps/SampleVirtualShadowMap.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/CloudShadows.slang"

// Fast single-tap volumetric Virtual Shadow Map lookup along a mid-air raymarch point (no surface normal-offset needed).
float sampleVolumetricVirtualShadowVisibility(Sampler2D virtualShadowPhysicalAtlasTexture,
                                              VirtualShadowMapUniforms virtualShadowMapUniforms,
                                              VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer,
                                              float3 anchorPointMeters, float eyeDistanceMeters,
                                              out bool sampledValidOut) {
    sampledValidOut = false;
    const float sunElevationFade = virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.x;
    const float farFadeEndMeters = virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.w;
    if (abs(virtualShadowMapUniforms.lightDirectionAndActiveSelector.w - 1.0) > 0.25 ||
        sunElevationFade <= 1.0e-4 || eyeDistanceMeters >= farFadeEndMeters) {
        return 1.0;
    }

    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowMapUniforms, anchorPointMeters);
    int2 initialGlobalPage = int2(0, 0);
    const int optimalLevel = resolveVirtualShadowClipmapLevel(
        virtualShadowMapUniforms, lightSpacePointMeters.xy, eyeDistanceMeters, 0, initialGlobalPage);
    if (optimalLevel < 0) {
        return 1.0;
    }

    [loop]
    for (int candidateLevel = optimalLevel; candidateLevel < int(virtualShadowClipmapLevelCount); ++candidateLevel) {
        const float4 levelMetrics = virtualShadowMapUniforms.clipmapLevelMetrics[candidateLevel];
        const float pageWorldSizeMeters = levelMetrics.x;
        const float texelWorldSizeMeters = levelMetrics.y;
        const float receiverDepthNormalized =
            (lightSpacePointMeters.z - texelWorldSizeMeters * 0.85 - levelMetrics.z) * levelMetrics.w;
        if (receiverDepthNormalized <= 0.0 || receiverDepthNormalized >= 1.0) {
            continue;
        }
        const int2 globalPageCoordinate = int2(floor(lightSpacePointMeters.xy / pageWorldSizeMeters));
        uint2 physicalTileCoordinate = uint2(0u, 0u);
        if (tryLookupVirtualShadowPhysicalTile(virtualShadowMapUniforms, virtualShadowPageTableBuffer, candidateLevel,
                                               globalPageCoordinate, physicalTileCoordinate)) {
            sampledValidOut = true;
            const float rawVisibility = sampleVirtualShadowSingleTap(
                virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer,
                candidateLevel, globalPageCoordinate, physicalTileCoordinate, pageWorldSizeMeters,
                lightSpacePointMeters.xy, receiverDepthNormalized);
            const float farFadeStartMeters = virtualShadowMapUniforms.observerAnchorAndFadeStartMeters.w;
            const float farFade = smoothstep(farFadeStartMeters, farFadeEndMeters, eyeDistanceMeters);
            return lerp(1.0, rawVisibility, sunElevationFade * (1.0 - farFade));
        }
    }
    return 1.0;
}

// Compact 6-step toroidal SurfaceLightingClipmap horizon shadow check for mid-air volumetric scattering so tall
// off-screen and far-field alpine ridges cast coherent mountain light shafts across valleys.
float evaluateVolumetricClipmapHorizonShadow(Sampler2DArray surfaceLightingClipmapHeightTexture,
                                             SurfaceClipmapUniforms surfaceClipmap, float2 chartMeters,
                                             float sampleElevationMeters, float3 radialUpUnit, float3 sunDirectionUnit,
                                             float planetRadiusMeters, float solarAngularRadiusRadians,
                                             float maximumPlanetaryReliefMeters) {
    const float outerFadeWeight = computeClipmapOuterFadeWeight(surfaceClipmap, chartMeters);
    if (outerFadeWeight <= 1.0e-4) {
        return 1.0;
    }
    const float sunSineElevation = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float sampleRadiusRatio = min(planetRadiusMeters / max(planetRadiusMeters + max(sampleElevationMeters, 0.0), 1.0), 1.0);
    const float sampleHorizonCosine = -sqrt(max(0.0, 1.0 - sampleRadiusRatio * sampleRadiusRatio));
    const float angularRadius = clamp(solarAngularRadiusRadians, 0.002, 0.05);
    if (sunSineElevation <= sampleHorizonCosine - angularRadius) {
        return 0.0;
    }
    const float3 tangentRaw = sunDirectionUnit - radialUpUnit * sunSineElevation;
    const float tangentLengthSquared = dot(tangentRaw, tangentRaw);
    if (tangentLengthSquared < 1.0e-10 || sunSineElevation >= 0.999) {
        return 1.0;
    }
    const float inverseTangentLength = rsqrt(tangentLengthSquared);
    const float sunCosineElevation = tangentLengthSquared * inverseTangentLength;
    const float sunTangent = sunSineElevation / max(sunCosineElevation, 1.0e-4);
    const float lowerLimbTangent = sunTangent - angularRadius * (1.0 + sunTangent * sunTangent);
    const float upperLimbTangent = sunTangent + angularRadius * (1.0 + sunTangent * sunTangent);

    const float3 azimuthTangent = tangentRaw * inverseTangentLength;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float2 lightChartStepPerMeter =
        (azimuthTangent.xz - (chartMeters * inversePlanetRadius) * azimuthTangent.y) / max(radialUpUnit.y, 0.05);

    const int baseRingIndex = resolveBaseClipmapRing(surfaceClipmap, chartMeters);
    if (baseRingIndex >= 4) {
        return 1.0;
    }

    static const float marchStepDistancesMeters[6] = {28.0, 72.0, 185.0, 480.0, 1250.0, 3200.0};
    float maximumHorizonTangent = -1.0e5;
    [unroll]
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const float stepDistanceMeters = marchStepDistancesMeters[stepIndex];
        const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
        if (lowerLimbTangent > 0.0 &&
            (stepDistanceMeters * lowerLimbTangent + sphericalDropMeters) > maximumPlanetaryReliefMeters) {
            break;
        }
        const int minimumRing = stepDistanceMeters < 90.0 ? 0 : (stepDistanceMeters < 380.0 ? 1 : 2);
        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampledClipmap = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmapHeightTexture, surfaceClipmap,
            chartMeters + lightChartStepPerMeter * stepDistanceMeters, max(baseRingIndex, minimumRing), sampleValid,
            sampledSpacingMeters);
        if (!sampleValid) {
            break;
        }
        const float biasMeters = 0.5 + 0.08 * sampledSpacingMeters;
        const float horizonTangent =
            (sampledClipmap.r - sampleElevationMeters - sphericalDropMeters - biasMeters) / stepDistanceMeters;
        maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
        if (maximumHorizonTangent >= upperLimbTangent) {
            return 1.0 - outerFadeWeight;
        }
    }
    const float visibility =
        (maximumHorizonTangent <= lowerLimbTangent)
            ? 1.0
            : (1.0 - smoothstep(lowerLimbTangent, max(upperLimbTangent, lowerLimbTangent + 1.0e-4),
                                maximumHorizonTangent));
    return lerp(1.0, visibility, outerFadeWeight);
}

// Evaluates exact spherical Earth-shadow disc visibility for a mid-air raymarch point so both crepuscular and
// twilight anticrepuscular beams clip accurately at the planet's curved shadow cone.
float evaluateVolumetricSphericalSolarVisibility(float sampleRadiusMeters, float planetRadiusMeters,
                                                 float solarZenithCosine, float solarAngularRadiusRadians) {
    const float radiusRatio = min(planetRadiusMeters / max(sampleRadiusMeters, 1.0), 1.0);
    const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    const float transitionHalfWidth = radiusRatio * max(solarAngularRadiusRadians, 0.00465);
    return smoothstep(horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth,
                      solarZenithCosine);
}

// Evaluates Rayleigh + Mie phase functions for forward crepuscular beams and 180-deg backscattered twilight
// anticrepuscular beams (Lynch & Livingston 2001).
void evaluateEpipolarScatteringPhases(float cosineScatteringAngle, float mieAsymmetry, bool antisolarMode,
                                      out float rayleighPhaseOut, out float miePhaseOut) {
    rayleighPhaseOut = evaluateRayleighPhase(cosineScatteringAngle);
    if (antisolarMode) {
        miePhaseOut = 0.25 * evaluateHenyeyGreensteinPhase(cosineScatteringAngle, -0.35) +
                      0.75 * evaluateHenyeyGreensteinPhase(cosineScatteringAngle, 0.15);
    } else {
        const float effectiveMieAsymmetry = clamp(max(mieAsymmetry, 0.68), 0.68, 0.82);
        const float forwardMiePhase = min(evaluateHenyeyGreensteinPhase(cosineScatteringAngle, effectiveMieAsymmetry), 3.2);
        miePhaseOut = 0.72 * forwardMiePhase + 0.28 * evaluateHenyeyGreensteinPhase(cosineScatteringAngle, 0.35);
    }
}

// Exact spherical ray-shell intersection against the planetary cloud deck macro field along sunDirectionUnit so
// cumulus banks behind the observer cast coherent 3D grazing twilight shadows producing anticrepuscular rays.
float evaluateVolumetricTwilightCloudShadow(float3 chartRadialUpUnit, float3 chartSunDirectionUnit,
                                            float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
                                            float planetRadiusMeters, float sampleAltitudeMeters,
                                            AtmosphericOpticalUniforms optics) {
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4) {
        return 1.0;
    }
    const float cloudMidpointAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.5 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudShellRadiusMeters = planetRadiusMeters + max(cloudMidpointAltitudeMeters, 100.0);
    const float sampleRadiusMeters = max(planetRadiusMeters + max(sampleAltitudeMeters, 0.0), 1.0);
    const float3 worldUpRaw =
        chartEastWorld * chartRadialUpUnit.x + chartUpWorld * chartRadialUpUnit.y + chartSouthWorld * chartRadialUpUnit.z;
    const float3 worldSunRaw =
        chartEastWorld * chartSunDirectionUnit.x + chartUpWorld * chartSunDirectionUnit.y +
        chartSouthWorld * chartSunDirectionUnit.z;
    const float3 worldUpUnit = dot(worldUpRaw, worldUpRaw) > 1.0e-6 ? normalize(worldUpRaw) : chartRadialUpUnit;
    const float3 worldSunUnit = dot(worldSunRaw, worldSunRaw) > 1.0e-6 ? normalize(worldSunRaw) : chartSunDirectionUnit;

    const float radialProjectionMeters = sampleRadiusMeters * dot(worldUpUnit, worldSunUnit);
    const float radialOffsetSquared = sampleRadiusMeters * sampleRadiusMeters - cloudShellRadiusMeters * cloudShellRadiusMeters;
    const float discriminant = radialProjectionMeters * radialProjectionMeters - radialOffsetSquared;
    if (discriminant <= 0.0) {
        return 1.0;
    }
    const float rootDiscriminant = sqrt(discriminant);
    const float hitDistanceMeters = (radialOffsetSquared < 0.0)
                                        ? (-radialProjectionMeters + rootDiscriminant)
                                        : (-radialProjectionMeters - rootDiscriminant);
    if (hitDistanceMeters <= 0.0 || hitDistanceMeters > 180000.0) {
        return 1.0;
    }
    const float3 cloudHitDirection = normalize(worldUpUnit * sampleRadiusMeters + worldSunUnit * hitDistanceMeters);
    const float macroField = sampleCloudMacroField(applyCloudCoriolisShear(cloudHitDirection));
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
    const float shadowDensity =
        saturate((macroField - threshold) / max(1.0 - threshold, 0.12)) * smoothstep(0.0, 0.05, cloudCoverage);
    const float distanceFade = 1.0 - smoothstep(130000.0, 180000.0, hitDistanceMeters);
    return lerp(1.0, 0.08, shadowDensity * distanceFade);
}

float evaluateEpipolarCloudShadowVisibility(bool antisolarMode, float solarZenithCosine, float3 radialUpUnit,
                                            float3 sunDirectionUnit, float3 chartEastWorld, float3 chartUpWorld,
                                            float3 chartSouthWorld, float planetRadiusMeters,
                                            float sampleAltitudeMeters, AtmosphericOpticalUniforms optics) {
    const float surfaceShadowWeight = antisolarMode ? 0.0 : smoothstep(0.12, 0.24, solarZenithCosine);
    if (surfaceShadowWeight <= 0.0) {
        return evaluateVolumetricTwilightCloudShadow(
            radialUpUnit, sunDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld, planetRadiusMeters,
            sampleAltitudeMeters, optics);
    }
    if (surfaceShadowWeight >= 1.0) {
        return evaluateSurfaceChartCloudShadow(radialUpUnit, sunDirectionUnit, chartEastWorld, chartUpWorld,
                                               chartSouthWorld, planetRadiusMeters, sampleAltitudeMeters, optics);
    }
    const float twilightVisibility = evaluateVolumetricTwilightCloudShadow(
        radialUpUnit, sunDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld, planetRadiusMeters,
        sampleAltitudeMeters, optics);
    const float surfaceVisibility = evaluateSurfaceChartCloudShadow(
        radialUpUnit, sunDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld, planetRadiusMeters,
        sampleAltitudeMeters, optics);
    return lerp(twilightVisibility, surfaceVisibility, surfaceShadowWeight);
}
