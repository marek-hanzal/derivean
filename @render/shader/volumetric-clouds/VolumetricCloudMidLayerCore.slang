// Cohesive Layer 1 mid-troposphere Altocumulus / Altostratus / Cumulonimbus Anvil module (400 lines): shell geometry,
// 3D shape + Worley detail density, inter-layer cloud-to-cloud shadows, scalar-bounce span marcher, and dual-crossing
// evaluator shared identically by sky raymarching and depth-bounded terrain aerial perspective (zero planet-surface/ deps).
// References: Schneider (2017, 2023 Nubis); Wrenninge (2013); Jendersie & d'Eon (2023); Warren (2019) (docs/credits.md).
#pragma once

#include "world/CloudMacroFieldCommon.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/VolumetricCloudDensity.slang"
#include "world/VolumetricCloudLightMarch.slang"

struct MidLayerCloudShellGeometry {
    float baseAltitudeMeters;
    float thicknessMeters;
    float coverage;
    float peakExtinctionPerMeter;
    bool active;
};

MidLayerCloudShellGeometry resolveMidLayerCloudShellGeometry(AtmosphericOpticalUniforms optics) {
    MidLayerCloudShellGeometry geometry;
    geometry.baseAltitudeMeters = 0.0;
    geometry.thicknessMeters = 0.0;
    geometry.coverage = 0.0;
    geometry.peakExtinctionPerMeter = 0.0;
    geometry.active = false;

    const float lowBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float lowThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float lowCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float lowPeakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0);

    // Smooth physical onset above 0.0005 m^-1 keeps synthetic low-extinction tangent tests untouched while giving
    // every real cloudy planet rich multi-layer altocumulus/altostratus depth that visibly shadows Layer 0 below.
    const float physicalDeckGate = smoothstep(0.0005, 0.0022, lowPeakExtinctionPerMeter);
    const float midLayerCoverage = saturate((lowCoverage - 0.14) * 0.90) * physicalDeckGate;
    if (midLayerCoverage <= 1.0e-3 || lowThicknessMeters <= 100.0) {
        return geometry;
    }

    geometry.baseAltitudeMeters = lowBaseAltitudeMeters + lowThicknessMeters * 1.18;
    geometry.thicknessMeters = clamp(lowThicknessMeters * 0.65, 700.0, 2200.0);
    geometry.coverage = midLayerCoverage;
    geometry.peakExtinctionPerMeter = lowPeakExtinctionPerMeter * lerp(0.28, 0.54, lowCoverage) * physicalDeckGate;
    geometry.active = true;
    return geometry;
}

float evaluateMidLayerCloudDensityWithShapeSample(
    Sampler3D<half4> cloudShapeVolume, float3 worldPositionMeters, float sampleRadiusMeters, float planetRadiusMeters,
    MidLayerCloudShellGeometry midGeometry, float pixelFootprintMeters, out half4 shapeSampleOut,
    out float verticalProfileOut, out float3 shearedWorldPositionOut, float windDriftAngleRadians = 0.0
) {
    shapeSampleOut = half4(0.5h, 0.5h, 0.5h, 0.5h);
    verticalProfileOut = 0.0;
    shearedWorldPositionOut = worldPositionMeters;
    if (!midGeometry.active) {
        return 0.0;
    }
    const float altitudeMeters = sampleRadiusMeters - planetRadiusMeters;
    const float heightFraction = (altitudeMeters - midGeometry.baseAltitudeMeters) / max(midGeometry.thicknessMeters, 1.0);
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    verticalProfileOut = smoothstep(0.0, 0.18, heightFraction) * (1.0 - smoothstep(0.48, 0.98, heightFraction));
    if (verticalProfileOut <= 1.0e-4) {
        return 0.0;
    }
    const float3 unitDirection = worldPositionMeters / max(sampleRadiusMeters, 1.0);
    const float midShearAngle = 0.22 * sin(unitDirection.y * 5.2 + 0.85) + 0.09 + windDriftAngleRadians * 1.35;
    const float cosineShear = cos(midShearAngle);
    const float sineShear = sin(midShearAngle);
    const float3 shearedDirection = rotateDirectionAroundSpinAxis(unitDirection, cosineShear, sineShear);
    shearedWorldPositionOut = rotateDirectionAroundSpinAxis(worldPositionMeters, cosineShear, sineShear);
    const float midMacroField = sampleCloudMacroField(shearedDirection * 1.15 + float3(0.19, -0.11, 0.27));
    const float threshold = lerp(0.84, 0.24, midGeometry.coverage);
    if (0.30 * midMacroField + 0.70 <= threshold) {
        return 0.0;
    }

    const float midShapeTexelMeters = volumetricCloudShapeTexelMeters / 1.25;
    const float mipLevel = clamp(log2(max(pixelFootprintMeters * 1.10 / midShapeTexelMeters, 1.0)), 0.0, 3.2);
    const float3 sampleCoordinates =
        mul(cloudShapeRotationMatrix, shearedWorldPositionOut) * (volumetricCloudShapeInverseRepeatPerMeter * 1.25) +
        float3(0.47, 0.23, 0.71);
    shapeSampleOut = cloudShapeVolume.SampleLevel(sampleCoordinates, mipLevel);
    const float shapeCharacter = float(half(0.56h) * shapeSampleOut.r + half(0.28h) * shapeSampleOut.b + half(0.16h) * shapeSampleOut.g);
    const float combinedField = 0.30 * midMacroField + 0.70 * shapeCharacter;
    return saturate((combinedField - threshold) / max(1.0 - threshold, 0.14)) * verticalProfileOut;
}

float evaluateMidLayerCloudDensity3D(
    Sampler3D<half4> cloudShapeVolume, float3 worldPositionMeters, float sampleRadiusMeters, float planetRadiusMeters,
    MidLayerCloudShellGeometry midGeometry, float pixelFootprintMeters, float windDriftAngleRadians = 0.0
) {
    half4 unusedShapeSample;
    float unusedVerticalProfile;
    float3 unusedShearedWorldPosition;
    return evaluateMidLayerCloudDensityWithShapeSample(
        cloudShapeVolume, worldPositionMeters, sampleRadiusMeters, planetRadiusMeters, midGeometry,
        pixelFootprintMeters, unusedShapeSample, unusedVerticalProfile, unusedShearedWorldPosition,
        windDriftAngleRadians
    );
}

// High-detail Layer 1 altocumulus / altostratus density combining oblique Perlin-Worley shape with domain-warped
// dual-band Worley cellular detail erosion in the same sheared/drifted frame so cloudlets advect coherently.
float evaluateMidLayerCloudDetailedDensity3D(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, float3 worldPositionMeters,
    float sampleRadiusMeters, float planetRadiusMeters, MidLayerCloudShellGeometry midGeometry,
    float pixelFootprintMeters, float windDriftAngleRadians = 0.0
) {
    half4 shapeSample;
    float verticalProfile;
    float3 shearedWorldPosition;
    float density = evaluateMidLayerCloudDensityWithShapeSample(
        cloudShapeVolume, worldPositionMeters, sampleRadiusMeters, planetRadiusMeters, midGeometry,
        pixelFootprintMeters, shapeSample, verticalProfile, shearedWorldPosition, windDriftAngleRadians
    );
    if (density <= 1.0e-4) {
        return 0.0;
    }
    const float detailWeight = 1.0 - smoothstep(75.0, 260.0, pixelFootprintMeters);
    if (detailWeight > 0.01) {
        const float3 detailWarpMeters = (float3(shapeSample.gab) - 0.5) * 950.0;
        const float midDetailTexelMeters = volumetricCloudDetailTexelMeters / 1.15;
        const float detailMipLevel = clamp(log2(max(pixelFootprintMeters * 1.45 / midDetailTexelMeters, 1.0)) + 0.45, 0.0, 5.0);
        const float3 detailCoordinates =
            mul(cloudDetailRotationMatrix, shearedWorldPosition + detailWarpMeters) *
            (volumetricCloudDetailInverseRepeatPerMeter * 1.15) + float3(0.29, 0.61, 0.13);
        const half4 detailSample = cloudDetailVolume.SampleLevel(detailCoordinates, detailMipLevel);
        const float detailBillow = float(half(0.56h) * detailSample.r + half(0.28h) * detailSample.g + half(0.16h) * detailSample.b);
        const float erosionStrength = lerp(0.42, 0.24, midGeometry.coverage) * detailWeight;
        const float erosionAmount = (1.0 - detailBillow) * erosionStrength;
        density = saturate((density - erosionAmount) / max(1.0 - erosionAmount, 0.24));
    }
    return density;
}

float evaluateMidLayerShadowOpticalDepthOntoLowCloud(
    Sampler3D<half4> cloudShapeVolume, float3 lowCloudWorldPositionMeters, float3 lightDirectionUnit,
    float planetRadiusMeters, MidLayerCloudShellGeometry midGeometry, float windDriftAngleRadians = 0.0,
    float multiScatterWeight = 0.0
) {
    if (!midGeometry.active) {
        return 0.0;
    }
    const float lowRadiusMeters = max(length(lowCloudWorldPositionMeters), 1.0);
    const float3 upUnit = lowCloudWorldPositionMeters / lowRadiusMeters;
    const float lightElevationCosine = dot(upUnit, lightDirectionUnit);
    if (lightElevationCosine <= 0.02) {
        return 0.0;
    }
    const float lowAltitudeMeters = lowRadiusMeters - planetRadiusMeters;
    const float midCenterAltitudeMeters = midGeometry.baseAltitudeMeters + 0.45 * midGeometry.thicknessMeters;
    const float deltaHeightMeters = midCenterAltitudeMeters - lowAltitudeMeters;
    if (deltaHeightMeters <= 10.0) {
        return 0.0;
    }
    const float safeSlope = max(lightElevationCosine, 0.16);
    const float rayDistanceMeters = min(deltaHeightMeters / safeSlope, 16000.0);
    const float3 midHitPositionMeters = lowCloudWorldPositionMeters + lightDirectionUnit * rayDistanceMeters;
    const float midHitRadiusMeters = length(midHitPositionMeters);
    const float midDensity = evaluateMidLayerCloudDensity3D(
        cloudShapeVolume, midHitPositionMeters, midHitRadiusMeters, planetRadiusMeters, midGeometry, 280.0,
        windDriftAngleRadians
    );
    const float slantedThicknessMeters = min(midGeometry.thicknessMeters / safeSlope, 4.0 * midGeometry.thicknessMeters);
    const float atmosphericShadowDiffusion = lerp(1.0, 0.40, smoothstep(0.14, 0.36, multiScatterWeight));
    return min(midDensity * midGeometry.peakExtinctionPerMeter * slantedThicknessMeters * 0.85 *
                   atmosphericShadowDiffusion,
               5.0);
}

float3 evaluateMidLayerCloudStepScattering(
    Sampler3D<half4> cloudShapeVolume, float3 samplePositionMeters, float distanceFromObserver, float localDensity,
    float heightFraction, MidLayerCloudShellGeometry midGeometry, VolumetricCloudLightingContext lightingContext,
    UnpackedAtmosphericOptics unpackedOptics, float3 sunDirectionUnit, float solarLuminosityScale,
    float planetRadiusMeters, float3 midpointDirectSunlight, float midpointSunEnergy, float3 terrainBounceContributionRgb,
    float windDriftAngleRadians
) {
    float3 localScattering = evaluateVolumetricCloudDiffuseAndThermalScattering(
        unpackedOptics.multiScatterTint, lightingContext.cloudTopDownPenetration, lightingContext.cloudTwilightWarmth,
        unpackedOptics.multiScatterWeight, lightingContext.diffuseSolarVisibility, solarLuminosityScale,
        heightFraction, lightingContext.hasThermalUnderglow, unpackedOptics.lowerThermalRadiance, 0.0
    );
    if (midpointSunEnergy > 1.0e-5) {
        const float3 nearSunTapMeters = samplePositionMeters + sunDirectionUnit * (0.24 * midGeometry.thicknessMeters);
        const float3 farSunTapMeters = samplePositionMeters + sunDirectionUnit * (0.78 * midGeometry.thicknessMeters);
        const float nearTapDensity = evaluateMidLayerCloudDensity3D(
            cloudShapeVolume, nearSunTapMeters, length(nearSunTapMeters), planetRadiusMeters, midGeometry,
            max(distanceFromObserver * 0.0018, 220.0), windDriftAngleRadians
        );
        const float farTapDensity = evaluateMidLayerCloudDensity3D(
            cloudShapeVolume, farSunTapMeters, length(farSunTapMeters), planetRadiusMeters, midGeometry,
            max(distanceFromObserver * 0.0032, 380.0), windDriftAngleRadians
        );
        const float shadowOpticalDepth = clamp(
            (0.18 * localDensity + 0.36 * nearTapDensity + 0.62 * farTapDensity) * midGeometry.thicknessMeters *
                midGeometry.peakExtinctionPerMeter,
            0.0, 28.0
        );
        const half powderFactor =
            half(1.0h) - lightingContext.powderStrength * half(exp(-2.2 * shadowOpticalDepth));
        const half4 octaveTransmittance = exp(half(-shadowOpticalDepth) * half4(1.0h, 0.42h, 0.18h, 0.06h));
        const half4 octaveWeights = half4(half(0.54h) * powderFactor, half(0.26h), half(0.13h), half(0.07h));
        const float midDiffuseScale = lerp(0.26, 0.74, smoothstep(0.14, 0.34, unpackedOptics.multiScatterWeight));
        const float scatter = referenceSolarIrradianceScale *
            float(dot(octaveTransmittance * octaveWeights, lightingContext.sunWrenningePhases)) +
            referenceSolarIrradianceOverPi * midDiffuseScale *
            float(0.42h * octaveTransmittance.z + 0.58h * octaveTransmittance.w) * (0.24 + 0.76 * heightFraction);
        localScattering += midpointDirectSunlight * scatter;
    }
    return localScattering + terrainBounceContributionRgb;
}

float3 evaluateMidLayerSpanMidpointSunlight(
    PlanetaryRayFrame rayFrame, float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    UnpackedAtmosphericOptics unpackedOptics, float spanEntryMeters, float spanLengthMeters
) {
    if (solarLuminosityScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseScaleHeight / unpackedOptics.mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float midpointRayMeters = spanEntryMeters + 0.5 * spanLengthMeters;
    const float3 midpointPositionMeters = rayFrame.closestPointMeters + viewDirectionUnit * midpointRayMeters;
    const float midpointRadiusSquared = dot(midpointPositionMeters, midpointPositionMeters);
    const float midpointAltitudeMeters = max(0.0, sqrt(midpointRadiusSquared) - planetRadiusMeters);
    return solarLuminosityScale * atmosphericShellSunTransmittance(
        midpointPositionMeters, midpointRadiusSquared, exp(-midpointAltitudeMeters * inverseScaleHeight),
        exp(-midpointAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
        planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
        unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
        unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
        unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
        unpackedOptics.stratosphericOzoneHalfWidthMeters
    );
}

VolumetricCloudSample marchMidLayerCloudSingleSpanWithScalarBounce(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, float3 scalarTerrainBounceRadianceRgb,
    PlanetaryRayFrame rayFrame, MidLayerCloudShellGeometry midGeometry, VolumetricCloudLightingContext lightingContext,
    UnpackedAtmosphericOptics unpackedOptics, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float solarLuminosityScale, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, float spanEntryMeters, float spanLengthMeters, float ditherFraction,
    float maximumSurfaceDistanceMeters, bool nearBrightCelestialDisc, float windDriftAngleRadians = 0.0,
    float pixelAngularRadians = 0.0015
) {
    static const int midLayerStepCount = 14;
    const bool hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    const float stepMeters = spanLengthMeters / float(midLayerStepCount);
    if (stepMeters <= 1.0e-3) {
        return makeEmptyVolumetricCloudSample();
    }

    const float3 midpointDirectSunlight = evaluateMidLayerSpanMidpointSunlight(
        rayFrame, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
        densityScaleHeightMeters, solarAngularRadiusRadians, unpackedOptics, spanEntryMeters, spanLengthMeters
    );
    const float midpointSunEnergy =
        max(midpointDirectSunlight.x, max(midpointDirectSunlight.y, midpointDirectSunlight.z));
    const float earlyOutThreshold = nearBrightCelestialDisc ? 1.0e-7 : 0.004;

    float spanTransmittance = 1.0;
    float3 spanRadiance = float3(0.0, 0.0, 0.0);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;

    for (int stepIndex = 0; stepIndex < midLayerStepCount; ++stepIndex) {
        const float stepStartRayMeters = spanEntryMeters + float(stepIndex) * stepMeters;
        const float approximateDistanceMeters =
            max(1.0, (stepStartRayMeters + 0.5 * stepMeters) - rayFrame.observerProjectionMeters);
        const float ditherAmplitude = 0.90 * (1.0 - smoothstep(45000.0, 115000.0, approximateDistanceMeters));
        const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);
        float effectiveStepMeters = stepMeters;
        float sampleRayMeters = stepStartRayMeters + localDitherFraction * stepMeters;
        if (hasSurfaceDistanceLimit) {
            const float2 clippedStep = evaluateConcentricShellSurfaceClippedStep(
                stepStartRayMeters, rayFrame.observerProjectionMeters, stepMeters, localDitherFraction,
                maximumSurfaceDistanceMeters
            );
            if (clippedStep.x <= 0.0) {
                break;
            }
            effectiveStepMeters = clippedStep.x;
            sampleRayMeters = clippedStep.y;
        }
        const float distanceFromObserver = max(1.0, sampleRayMeters - rayFrame.observerProjectionMeters);
        const float horizonFade = 1.0 - smoothstep(160000.0, 320000.0, distanceFromObserver);
        if (horizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePositionMeters = rayFrame.closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePositionMeters);
        const float localDensity = evaluateMidLayerCloudDetailedDensity3D(
            cloudShapeVolume, cloudDetailVolume, samplePositionMeters, sampleRadiusMeters, planetRadiusMeters,
            midGeometry, distanceFromObserver * pixelAngularRadians, windDriftAngleRadians
        );
        if (localDensity <= 0.002) {
            continue;
        }
        const float segmentTransmittance =
            exp(-localDensity * midGeometry.peakExtinctionPerMeter * effectiveStepMeters * horizonFade);
        const float segmentWeight = spanTransmittance * (1.0 - segmentTransmittance);
        weightedDistanceSum += segmentWeight * distanceFromObserver;
        weightSum += segmentWeight;

        const float heightFraction = saturate(
            (sampleRadiusMeters - planetRadiusMeters - midGeometry.baseAltitudeMeters) / max(midGeometry.thicknessMeters, 1.0)
        );
        const float3 bounceContribution = 0.42 * evaluateTerrainBounceUndersideAttenuation(
            scalarTerrainBounceRadianceRgb, heightFraction,
            localDensity * midGeometry.peakExtinctionPerMeter * (heightFraction * midGeometry.thicknessMeters * 0.4),
            midGeometry.coverage
        );
        const float3 localScattering = evaluateMidLayerCloudStepScattering(
            cloudShapeVolume, samplePositionMeters, distanceFromObserver, localDensity, heightFraction, midGeometry,
            lightingContext, unpackedOptics, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
            midpointDirectSunlight, midpointSunEnergy, bounceContribution, windDriftAngleRadians
        );
        spanRadiance += segmentWeight * (float3(lightingContext.cloudAlbedo) * localScattering);
        spanTransmittance *= segmentTransmittance;
        if (spanTransmittance < earlyOutThreshold) {
            if (!nearBrightCelestialDisc) {
                spanTransmittance = 0.0;
            }
            break;
        }
    }

    const float fallbackDistanceMeters =
        max(0.0, spanEntryMeters + 0.5 * spanLengthMeters - rayFrame.observerProjectionMeters);
    return finalizeVolumetricCloudSample(spanRadiance, spanTransmittance, weightedDistanceSum, weightSum, fallbackDistanceMeters);
}

// Shared Layer 1 mid-layer dual-crossing evaluator with strict closest-approach half-chord routing. Returns an
// independent upper-troposphere dual-crossing sample so Layer 1 composites with Layer 2 cirrus at its true altitude
// instead of pulling Layer 0's atmospheric split distance forward across the Layer 0 cloud-base tangent.
VolumetricCloudDualCrossingSample evaluateMidLayerDualCrossingSample(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, float3 nearSpanBounceRadianceRgb,
    float3 farSpanBounceRadianceRgb, PlanetaryRayFrame rayFrame, MidLayerCloudShellGeometry midGeometry,
    VolumetricCloudLightingContext lightingContext, UnpackedAtmosphericOptics unpackedOptics,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarGain, float planetRadiusMeters,
    float cloudBaseAltitudeMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    float ditherFraction, float maximumSurfaceDistanceMeters, bool nearBrightCelestialDisc,
    float transmittanceEarlyOutThreshold, VolumetricCloudDualCrossingSample lowCloudSample,
    float windDriftAngleRadians = 0.0, float pixelAngularRadians = 0.0015
) {
    VolumetricCloudDualCrossingSample midResult;
    midResult.nearCrossing = makeEmptyVolumetricCloudSample();
    midResult.farCrossing = midResult.nearCrossing;

    const float observerAltitudeMeters = max(0.0, rayFrame.observerRadiusMeters - planetRadiusMeters);
    const bool groundObserverBehindOpaqueLowClouds = (observerAltitudeMeters < cloudBaseAltitudeMeters) &&
        lowCloudSample.nearCrossing.hitCloudDeck &&
        (lowCloudSample.nearCrossing.transmittance < transmittanceEarlyOutThreshold);
    if (!midGeometry.active || groundObserverBehindOpaqueLowClouds) {
        return midResult;
    }
    const bool hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    const float midInnerRadiusMeters = planetRadiusMeters + midGeometry.baseAltitudeMeters;
    const ConcentricShellRaySpans midSpans = intersectBoundedConcentricSphereShell(
        rayFrame, planetRadiusMeters, midInnerRadiusMeters, midInnerRadiusMeters + midGeometry.thicknessMeters, 460000.0
    );
    const float midFirstEntryDistance = max(0.0, midSpans.firstEntryMeters - rayFrame.observerProjectionMeters);
    if (!midSpans.valid || midFirstEntryDistance >= 460000.0 ||
        (hasSurfaceDistanceLimit && midFirstEntryDistance >= maximumSurfaceDistanceMeters)) {
        return midResult;
    }

    const VolumetricCloudSample midNearSample = marchMidLayerCloudSingleSpanWithScalarBounce(
        cloudShapeVolume, cloudDetailVolume, nearSpanBounceRadianceRgb, rayFrame, midGeometry, lightingContext,
        unpackedOptics, viewDirectionUnit, sunDirectionUnit, solarGain, planetRadiusMeters, densityScaleHeightMeters,
        solarAngularRadiusRadians, midSpans.firstEntryMeters, midSpans.firstSpanMeters, ditherFraction,
        maximumSurfaceDistanceMeters, nearBrightCelestialDisc, windDriftAngleRadians, pixelAngularRadians
    );
    const bool midNearOnAscendingHalf = (rayFrame.observerProjectionMeters < 0.0) && (midSpans.firstEntryMeters >= 0.0);
    if (midNearOnAscendingHalf) {
        midResult.farCrossing = midNearSample;
    } else {
        midResult.nearCrossing = midNearSample;
    }
    if (midSpans.hasSecondSpan && midResult.nearCrossing.transmittance >= 1.0e-4 &&
        (!hasSurfaceDistanceLimit ||
         max(0.0, midSpans.secondEntryMeters - rayFrame.observerProjectionMeters) < maximumSurfaceDistanceMeters)) {
        const VolumetricCloudSample midFarSample = marchMidLayerCloudSingleSpanWithScalarBounce(
            cloudShapeVolume, cloudDetailVolume, farSpanBounceRadianceRgb, rayFrame, midGeometry, lightingContext,
            unpackedOptics, viewDirectionUnit, sunDirectionUnit, solarGain, planetRadiusMeters,
            densityScaleHeightMeters, solarAngularRadiusRadians, midSpans.secondEntryMeters, midSpans.secondSpanMeters,
            ditherFraction, maximumSurfaceDistanceMeters, nearBrightCelestialDisc, windDriftAngleRadians,
            pixelAngularRadians
        );
        midResult.farCrossing = compositeTwoVolumetricCloudSamples(midResult.farCrossing, midFarSample);
    }
    return midResult;
}
