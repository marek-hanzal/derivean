// Cohesion note (275 lines): slice-bounded 3D volumetric cumulus and cirrus cloud deck integration for
// BakeAerialPerspectiveFroxels.comp.slang. Evaluates exact planetary-world cloud spans once per froxel ray and
// integrates slice-local optical depth and Wrenninge multi-scattering incrementally alongside the 6-band spectral
// atmospheric shell.
// References: Hillaire (2020); Wrenninge (2012, 2013); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/HighCirrusCloudSheet.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/VolumetricCloudLightMarch.slang"

struct FroxelCloudRayState {
    bool active;
    bool secondSpanActive;
    PlanetaryRayFrame worldRayFrame;
    ConcentricShellRaySpans spans;
    ActiveCloudSpanState firstSpanState;
    ActiveCloudSpanState secondSpanState;
    VolumetricCloudLightingContext lightingContext;
    float3 worldViewDirectionUnit;
    float3 worldSunDirectionUnit;
    float innerRadiusMeters;
    float cloudThicknessMeters;
    float inverseThickness;
    float cloudCoverage;
    float rayCoverageThreshold;
    float peakExtinctionPerMeter;
    float solarLuminosityScale;
    HighCirrusDualCrossingSample cirrusSample;
};

float3 transformFroxelChartVectorToWorld(
    float3 chartVector, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld
) {
    if (dot(chartUpWorld, chartUpWorld) <= 0.5) {
        return chartVector;
    }
    return chartEastWorld * chartVector.x + chartUpWorld * chartVector.y + chartSouthWorld * chartVector.z;
}

FroxelCloudRayState prepareFroxelCloudRayState(
    AerialPerspectiveFroxelBakeUniforms bakeUniforms, UnpackedAtmosphericOptics unpackedOptics,
    float3 localViewDirectionUnit, float3 localSunDirectionUnit, float planetRadiusMeters,
    float safeScaleHeightMeters, float inverseScaleHeight, float inverseMieScaleHeight,
    float atmosphereRadiusMeters, float maximumDistanceMeters
) {
    FroxelCloudRayState state = (FroxelCloudRayState)0;
    const float3 eastWorld = bakeUniforms.chartEastWorldAndReserved.xyz;
    const float3 upWorld = bakeUniforms.chartUpWorldAndReserved.xyz;
    const float3 southWorld = bakeUniforms.chartSouthWorldAndReserved.xyz;
    const float3 worldViewUnit =
        normalize(transformFroxelChartVectorToWorld(localViewDirectionUnit, eastWorld, upWorld, southWorld));
    const float3 worldObserverMeters = transformFroxelChartVectorToWorld(
        bakeUniforms.localObserverAndSolarRadiusRadians.xyz, eastWorld, upWorld, southWorld);
    const float3 worldSunUnit =
        normalize(transformFroxelChartVectorToWorld(localSunDirectionUnit, eastWorld, upWorld, southWorld));
    const float solarLuminosityScale = max(bakeUniforms.localCameraRightAndSolarLuminosity.w, 0.0);
    const float solarAngularRadiusRadians = max(bakeUniforms.localObserverAndSolarRadiusRadians.w, 0.0);

    const float cloudWindDriftSeconds = bakeUniforms.chartEastWorldAndReserved.w;
    const float windDriftAngleRadians =
        computeVolumetricCloudWindDriftAngleRadians(cloudWindDriftSeconds, planetRadiusMeters);

    // Fold high-altitude freezing-tropopause ice cirrus crossings into the froxel volume once per ray so terrain
    // viewed from above cirrus altitude stays on the fast froxel LUT without per-pixel fallback raymarching.
    state.cirrusSample = evaluateHighCirrusCloudSheet(
        worldViewUnit, worldSunUnit, solarLuminosityScale, worldObserverMeters, planetRadiusMeters,
        safeScaleHeightMeters, solarAngularRadiusRadians, bakeUniforms.atmosphericOptics, (EclipseGeometry)0, false,
        maximumDistanceMeters, cloudWindDriftSeconds);

    const float cloudBaseAltitudeMeters = bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float peakExtinctionPerMeter =
        max(bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) *
        smoothstep(0.0, 0.05, cloudCoverage);
    if (cloudCoverage <= 1.0e-4 || cloudThicknessMeters <= 1.0 || peakExtinctionPerMeter <= 1.0e-8) {
        return state;
    }

    const PlanetaryRayFrame worldRayFrame = buildPlanetaryRayFrame(worldObserverMeters, worldViewUnit);
    const float innerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        worldRayFrame, planetRadiusMeters, innerRadiusMeters, innerRadiusMeters + cloudThicknessMeters, 460000.0
    );
    const float entryDistanceMeters = max(0.0, spans.firstEntryMeters - worldRayFrame.observerProjectionMeters);
    if (!spans.valid || entryDistanceMeters >= maximumDistanceMeters || entryDistanceMeters >= 460000.0) {
        return state;
    }

    const float3 worldMoonDirection = transformFroxelChartVectorToWorld(
        bakeUniforms.localMoonDirectionAndIrradianceScale.xyz, eastWorld, upWorld, southWorld
    );
    const float rayCoverageThreshold = evaluateCloudCoverageThreshold(cloudCoverage);

    const ActiveCloudSpanState firstSpanState = buildActiveCloudSpanState(
        worldRayFrame.closestPointMeters, worldViewUnit, spans.firstEntryMeters, spans.firstExitMeters,
        planetRadiusMeters, rayCoverageThreshold, solarLuminosityScale, worldSunUnit, solarAngularRadiusRadians,
        atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics,
        windDriftAngleRadians
    );
    const bool secondSpanReachable = spans.hasSecondSpan &&
        max(0.0, spans.secondEntryMeters - worldRayFrame.observerProjectionMeters) < maximumDistanceMeters;
    const ActiveCloudSpanState secondSpanState = secondSpanReachable
        ? buildActiveCloudSpanState(
              worldRayFrame.closestPointMeters, worldViewUnit, spans.secondEntryMeters, spans.secondExitMeters,
              planetRadiusMeters, rayCoverageThreshold, solarLuminosityScale, worldSunUnit, solarAngularRadiusRadians,
              atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics,
              windDriftAngleRadians
          )
        : (ActiveCloudSpanState)0;
    if (!firstSpanState.hasPossibleClouds && !secondSpanState.hasPossibleClouds) {
        return state;
    }

    float3 midpointPosition = float3(0.0, 0.0, 0.0);
    float midpointRadiusMeters = 0.0;
    float midpointDistanceMeters = 0.0;
    evaluateConcentricShellSpanMidpoint(
        worldRayFrame, spans, worldViewUnit, midpointPosition, midpointRadiusMeters, midpointDistanceMeters
    );
    const float lunarUmbraWeight = saturate(bakeUniforms.planetRadiusAndPressureParameters.z) *
        smoothstep(0.0, 0.25, bakeUniforms.planetRadiusAndPressureParameters.y);

    state.active = true;
    state.secondSpanActive = secondSpanReachable && secondSpanState.hasPossibleClouds;
    state.worldRayFrame = worldRayFrame;
    state.spans = spans;
    state.firstSpanState = firstSpanState;
    state.secondSpanState = secondSpanState;
    state.lightingContext = prepareVolumetricCloudLightingContext(
        midpointPosition, midpointRadiusMeters, planetRadiusMeters, inverseScaleHeight, inverseMieScaleHeight,
        worldViewUnit, worldSunUnit, worldMoonDirection, bakeUniforms.localMoonDirectionAndIrradianceScale.w, 1.0,
        bakeUniforms.atmosphericOptics, unpackedOptics, lunarUmbraWeight
    );
    state.worldViewDirectionUnit = worldViewUnit;
    state.worldSunDirectionUnit = worldSunUnit;
    state.innerRadiusMeters = innerRadiusMeters;
    state.cloudThicknessMeters = cloudThicknessMeters;
    state.inverseThickness = 1.0 / cloudThicknessMeters;
    state.cloudCoverage = cloudCoverage;
    state.rayCoverageThreshold = rayCoverageThreshold;
    state.peakExtinctionPerMeter = peakExtinctionPerMeter;
    state.solarLuminosityScale = solarLuminosityScale;
    return state;
}

void integrateFroxelCloudSpanInterval(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, FroxelCloudRayState state,
    ActiveCloudSpanState spanState, UnpackedAtmosphericOptics unpackedOptics, float spanEntryMeters,
    float spanLengthMeters, float intervalLeftMeters, float intervalRightMeters, float priorTotalTransmittance,
    inout float sliceCloudTransmittance, inout float3 sliceCloudRadiance
) {
    const float clampedLeft = max(intervalLeftMeters, spanEntryMeters);
    const float clampedRight = min(intervalRightMeters, spanEntryMeters + spanLengthMeters);
    const float overlapMeters = clampedRight - clampedLeft;
    if (overlapMeters <= 1.0e-3 || !spanState.hasPossibleClouds) {
        return;
    }
    const int substepCount = overlapMeters > 3200.0 ? 3 : (overlapMeters > 1200.0 ? 2 : 1);
    const float substepMeters = overlapMeters / float(substepCount);
    const float inverseSpanMeters = 1.0 / max(spanLengthMeters, 1.0e-3);
    for (int substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        const float cumulativeTransmittance = priorTotalTransmittance * sliceCloudTransmittance;
        if (cumulativeTransmittance < 0.004) {
            break;
        }
        const float sampleRayMeters = clampedLeft + (float(substepIndex) + 0.5) * substepMeters;
        const float distanceFromObserver = max(1.0, sampleRayMeters - state.worldRayFrame.observerProjectionMeters);
        const float horizonFade = 1.0 - smoothstep(240000.0, 460000.0, distanceFromObserver);
        if (horizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = state.worldRayFrame.closestPointMeters + state.worldViewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float3 sampleUpUnit = samplePosition / max(sampleRadiusMeters, 1.0);
        const float heightFraction = saturate((sampleRadiusMeters - state.innerRadiusMeters) * state.inverseThickness);
        const float spanFraction = saturate((sampleRayMeters - spanEntryMeters) * inverseSpanMeters);
        const float2 shearRotation =
            normalize(lerp(spanState.startShearRotation, spanState.endShearRotation, spanFraction));
        const float3 shearedPosition = rotateDirectionAroundSpinAxis(samplePosition, shearRotation.x, shearRotation.y);
        const float3 shearedUpUnit = rotateDirectionAroundSpinAxis(sampleUpUnit, shearRotation.x, shearRotation.y);
        const float macroField = spanFraction < 0.5
            ? lerp(spanState.macroStart, spanState.macroMidpoint, spanFraction * 2.0)
            : lerp(spanState.macroMidpoint, spanState.macroEnd, (spanFraction - 0.5) * 2.0);
        const float pixelFootprintMeters = distanceFromObserver * 0.0012;

        VolumetricCloudStepState stepState;
        const float localDensity = evaluateVolumetricCloudDensity3D(
            cloudShapeVolume, cloudDetailVolume, shearedPosition, shearedUpUnit, macroField, heightFraction,
            state.cloudCoverage, state.rayCoverageThreshold, pixelFootprintMeters, substepMeters,
            cumulativeTransmittance >= 0.015, stepState
        );
        if (localDensity <= 0.002) {
            continue;
        }
        const float segmentTransmittance =
            exp(-localDensity * state.peakExtinctionPerMeter * substepMeters * horizonFade);
        const float segmentWeight = sliceCloudTransmittance * (1.0 - segmentTransmittance);
        const float3 stepSunlight = lerp(spanState.startSunlight, spanState.endSunlight, spanFraction);
        const float stepSunEnergy = max(stepSunlight.x, max(stepSunlight.y, stepSunlight.z));
        const half undersideRelief = lerp(
            half(1.0h),
            lerp(half(0.45h), half(1.0h), smoothstep(half(0.0h), half(0.35h), half(heightFraction))),
            state.lightingContext.lowSunUndersideFactor);

        half3 directScattering = half3(0.0h, 0.0h, 0.0h);
        if (stepSunEnergy > 1.0e-5) {
            directScattering += evaluateVolumetricCloudSolarScattering(
                cloudShapeVolume, cloudDetailVolume, shearedPosition, shearedUpUnit, sampleUpUnit,
                state.worldSunDirectionUnit, shearRotation.x, shearRotation.y, macroField, heightFraction, localDensity,
                state.cloudThicknessMeters, state.inverseThickness, state.cloudCoverage, state.rayCoverageThreshold,
                state.peakExtinctionPerMeter, pixelFootprintMeters, substepMeters, stepState, cumulativeTransmittance,
                undersideRelief, state.lightingContext.powderStrength, state.lightingContext.sunWrenningePhases,
                stepSunlight, unpackedOptics.multiScatterWeight);
        }
        if (state.lightingContext.enableMoonlitClouds && stepSunEnergy < 0.08) {
            directScattering += evaluateVolumetricCloudLunarScattering(
                cloudShapeVolume, shearedPosition, shearedUpUnit, sampleUpUnit,
                state.lightingContext.normalizedMoonDirection, shearRotation.x, shearRotation.y, macroField,
                heightFraction, localDensity, state.cloudThicknessMeters, state.inverseThickness, state.cloudCoverage,
                state.rayCoverageThreshold, state.peakExtinctionPerMeter, pixelFootprintMeters, substepMeters,
                stepState, state.lightingContext.moonWrenningePhases, state.lightingContext.effectiveLunarGain,
                stepSunEnergy, state.lightingContext.effectiveLunarCloudTint);
        }
        const float3 totalScattering = float3(directScattering) + evaluateVolumetricCloudDiffuseAndThermalScattering(
            unpackedOptics.multiScatterTint, state.lightingContext.cloudTopDownPenetration,
            state.lightingContext.cloudTwilightWarmth, unpackedOptics.multiScatterWeight,
            state.lightingContext.diffuseSolarVisibility, state.solarLuminosityScale, heightFraction,
            state.lightingContext.hasThermalUnderglow, unpackedOptics.lowerThermalRadiance);
        sliceCloudRadiance += segmentWeight * (float3(state.lightingContext.cloudAlbedo) * totalScattering);
        sliceCloudTransmittance *= segmentTransmittance;
    }
}

void evaluateFroxelSliceClouds(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, FroxelCloudRayState state,
    UnpackedAtmosphericOptics unpackedOptics, float sliceStartDistanceMeters, float sliceEndDistanceMeters,
    float priorTotalTransmittance, out float sliceCloudTransmittanceOut, out float3 sliceCloudRadianceOut
) {
    sliceCloudTransmittanceOut = 1.0;
    sliceCloudRadianceOut = float3(0.0, 0.0, 0.0);
    if (priorTotalTransmittance < 0.004) {
        return;
    }
    if (state.cirrusSample.nearCrossing.hitCloudDeck &&
        state.cirrusSample.nearCrossing.meanHitDistanceMeters >= sliceStartDistanceMeters &&
        state.cirrusSample.nearCrossing.meanHitDistanceMeters < sliceEndDistanceMeters) {
        sliceCloudRadianceOut += sliceCloudTransmittanceOut * state.cirrusSample.nearCrossing.radiance;
        sliceCloudTransmittanceOut *= state.cirrusSample.nearCrossing.transmittance;
    }
    if (state.active) {
        const float worldLeftMeters = state.worldRayFrame.observerProjectionMeters + sliceStartDistanceMeters;
        const float worldRightMeters = state.worldRayFrame.observerProjectionMeters + sliceEndDistanceMeters;
        integrateFroxelCloudSpanInterval(
            cloudShapeVolume, cloudDetailVolume, state, state.firstSpanState, unpackedOptics,
            state.spans.firstEntryMeters, state.spans.firstSpanMeters, worldLeftMeters, worldRightMeters,
            priorTotalTransmittance, sliceCloudTransmittanceOut, sliceCloudRadianceOut
        );
        if (state.secondSpanActive) {
            integrateFroxelCloudSpanInterval(
                cloudShapeVolume, cloudDetailVolume, state, state.secondSpanState, unpackedOptics,
                state.spans.secondEntryMeters, state.spans.secondSpanMeters, worldLeftMeters, worldRightMeters,
                priorTotalTransmittance, sliceCloudTransmittanceOut, sliceCloudRadianceOut
            );
        }
    }
    if (state.cirrusSample.farCrossing.hitCloudDeck &&
        state.cirrusSample.farCrossing.meanHitDistanceMeters >= sliceStartDistanceMeters &&
        state.cirrusSample.farCrossing.meanHitDistanceMeters < sliceEndDistanceMeters) {
        sliceCloudRadianceOut += sliceCloudTransmittanceOut * state.cirrusSample.farCrossing.radiance;
        sliceCloudTransmittanceOut *= state.cirrusSample.farCrossing.transmittance;
    }
}
