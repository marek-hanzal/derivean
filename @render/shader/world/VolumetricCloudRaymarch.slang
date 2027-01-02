// 36-step geometrically-spaced 3D spherical volumetric cloud deck orchestrator for terrain foreground aerial
// perspective (reuses prepareVolumetricCloudRaySetupContext and compositeMidLayerIntoDualCrossing with zero clones).
// References: Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015); Schneider (2017, 2023) (docs/credits.md).
#pragma once

#include "world/VolumetricCloudSpanMarch.slang"

VolumetricCloudDualCrossingSample evaluateVolumetricCloudDeck3D(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 moonDirectionUnit, float lunarIrradianceScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
    out VolumetricCloudDualCrossingSample midLayerSampleOut,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    float maximumSurfaceDistanceMeters = -1.0, float lunarEclipseUmbraWeight = 0.0,
    float3 scalarTerrainBounceRadianceRgb = float3(0.0, 0.0, 0.0), float cloudWindDriftSeconds = 0.0
) {
    VolumetricCloudDualCrossingSample result;
    result.nearCrossing = makeEmptyVolumetricCloudSample();
    result.farCrossing = result.nearCrossing;
    midLayerSampleOut = result;

    const VolumetricCloudRaySetupContext context = prepareVolumetricCloudRaySetupContext(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, moonDirectionUnit, lunarIrradianceScale,
        observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters, optics, clipPositionPixels,
        eclipseGeometry, enableLunarEclipse, maximumSurfaceDistanceMeters, lunarEclipseUmbraWeight, false
    );
    if (!context.anyLayerActive) {
        return result;
    }

    const float windDriftAngleRadians =
        computeVolumetricCloudWindDriftAngleRadians(cloudWindDriftSeconds, planetRadiusMeters);
    if (context.lowSpanReachable) {
        static const int stepCount = 36;
        const VolumetricCloudDualSpanGrid grid = buildVolumetricCloudDualSpanGrid(context.spans, stepCount);
        const ActiveCloudSpanState firstSpanState = buildCloudSpanStateForContext(
            context, viewDirectionUnit, sunDirectionUnit, planetRadiusMeters, solarAngularRadiusRadians,
            context.spans.firstEntryMeters, context.spans.firstExitMeters, windDriftAngleRadians
        );
        const bool secondSpanReachable = isSecondCloudSpanReachable(context, maximumSurfaceDistanceMeters);
        if (firstSpanState.hasPossibleClouds) {
            result.nearCrossing = marchVolumetricCloudSingleSpan(
                cloudShapeVolume, cloudDetailVolume, context.rayFrame, firstSpanState, context.lightingContext,
                context.unpackedOptics, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
                context.innerRadiusMeters, context.cloudThicknessMeters, context.cloudCoverage,
                context.rayCoverageThreshold, context.peakExtinctionPerMeter, context.spans.totalSpanMeters,
                context.spans.firstEntryMeters, context.spans.firstSpanMeters, 0.0, grid.stretchRate,
                grid.inverseExponentialSpan, grid.stepRatio, context.ditherFraction, 0,
                context.spans.hasSecondSpan ? (grid.splitStepIndex + 1) : stepCount, 1.0, maximumSurfaceDistanceMeters,
                context.nearBrightCelestialDisc, context.midGeometry, planetRadiusMeters,
                scalarTerrainBounceRadianceRgb, windDriftAngleRadians
            );
        }
        const float untaperedNearTransmittance = result.nearCrossing.transmittance;
        if (secondSpanReachable && untaperedNearTransmittance >= context.transmittanceEarlyOutThreshold) {
            const ActiveCloudSpanState secondSpanState = buildCloudSpanStateForContext(
                context, viewDirectionUnit, sunDirectionUnit, planetRadiusMeters, solarAngularRadiusRadians,
                context.spans.secondEntryMeters, context.spans.secondExitMeters, windDriftAngleRadians
            );
            if (secondSpanState.hasPossibleClouds) {
                result.farCrossing = marchVolumetricCloudSingleSpan(
                    cloudShapeVolume, cloudDetailVolume, context.rayFrame, secondSpanState, context.lightingContext,
                    context.unpackedOptics, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
                    context.innerRadiusMeters, context.cloudThicknessMeters, context.cloudCoverage,
                    context.rayCoverageThreshold, context.peakExtinctionPerMeter, context.spans.totalSpanMeters,
                    context.spans.secondEntryMeters, context.spans.secondSpanMeters, context.spans.firstSpanMeters,
                    grid.stretchRate, grid.inverseExponentialSpan, grid.stepRatio, context.ditherFraction,
                    grid.splitStepIndex, stepCount, untaperedNearTransmittance, maximumSurfaceDistanceMeters,
                    context.nearBrightCelestialDisc, context.midGeometry, planetRadiusMeters,
                    scalarTerrainBounceRadianceRgb, windDriftAngleRadians
                );
            }
        }
        applyDualCrossingEarlyOutTaper(context.nearBrightCelestialDisc, untaperedNearTransmittance, result);
    }

    midLayerSampleOut = evaluateMidLayerDualCrossingSample(
        cloudShapeVolume, cloudDetailVolume, scalarTerrainBounceRadianceRgb, scalarTerrainBounceRadianceRgb,
        context.rayFrame, context.midGeometry, context.lightingContext, context.unpackedOptics, viewDirectionUnit,
        sunDirectionUnit, context.solarGain, planetRadiusMeters, context.cloudBaseAltitudeMeters,
        densityScaleHeightMeters, solarAngularRadiusRadians, context.ditherFraction, maximumSurfaceDistanceMeters,
        context.nearBrightCelestialDisc, context.transmittanceEarlyOutThreshold, result, windDriftAngleRadians
    );
    return result;
}
