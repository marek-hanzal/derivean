// Shared shoreline wavelet sampling, Layer A velocity-advected flow patch normal perturbation, and analytic 2x2
// ray-mapping Jacobian refractive caustic evaluation (with Daimon & Masumura 2007 R/G/B chromatic dispersion).
// Shared across GpuTranslucentFluid, ApplySubmergedCaustics, and CompositeUnderwaterGodRays so wave normals, seabed
// caustics, and underwater volumetric light shafts remain 100% phase-locked.
// References: Jeschke & Wojtan (2018, 2020); Shah, Konttinen & Pattanaik (2007); Daimon & Masumura (2007)
// (docs/credits.md).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/SurfaceWaterWaveFrame.slang"

// Reconstructs the normalized eye view ray and clamps underwater sightline distance by scene depth and water surface.
void reconstructSubmergedViewRayAndPathMeters(
    uint2 pixelCoordinate, VisibilityCameraFrameUniforms cameraFrame, UnifiedFluidSubmergedOpticsUniforms opticsUniforms,
    uint visibilityDepthBits, float defaultMaximumPathMeters, float surfaceDepthCeilingMeters, out float3 viewRayUnitOut,
    out float clampedPathMetersOut
) {
    const float2 viewportCoordinate =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 normalizedDevice = float2(viewportCoordinate.x * 2.0 - 1.0, 1.0 - viewportCoordinate.y * 2.0);
    const float3 eyeRelativeRay = cameraFrame.viewLookAndNearPlaneMeters.xyz +
                                  cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
                                  cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
    const float rayLength = max(length(eyeRelativeRay), 1.0e-5);
    viewRayUnitOut = eyeRelativeRay / rayLength;

    const float nearPlaneMeters = max(opticsUniforms.projectionNearFarAndFlags.x, 0.01);
    const float farPlaneMeters = max(opticsUniforms.projectionNearFarAndFlags.y, nearPlaneMeters + 1.0);
    float resolvedPathMeters = defaultMaximumPathMeters;
    if (visibilityDepthBits != 0u) {
        const float linearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(visibilityDepthBits), nearPlaneMeters, farPlaneMeters);
        if (isfinite(linearDepthMeters) && linearDepthMeters > 0.0) {
            resolvedPathMeters = min(linearDepthMeters * rayLength, surfaceDepthCeilingMeters);
        }
    }
    if (viewRayUnitOut.y > 0.02) {
        const float submersionDepthMeters = max(opticsUniforms.underwaterMediumParameters.y, 0.0);
        resolvedPathMeters = min(resolvedPathMeters, submersionDepthMeters / viewRayUnitOut.y);
    }
    clampedPathMetersOut = max(resolvedPathMeters, 0.0);
}

// Samples the #724 Jeschke & Wojtan Shoreline Water Surface Wavelets resolved field:
// x = elevationMeters, y = slopeEast, z = slopeSouth, w = physical surfBreakingIntensity.
float4 sampleShorelineWaveletField(Sampler2D shorelineWaveletFieldTexture, UnifiedFluidSamplingUniforms fluidUniforms,
                                   float2 chartPositionMeters, out float domainWeightOut) {
    domainWeightOut = 0.0;
    const float activeWeight = saturate(fluidUniforms.shorelineWaveletOriginSpanAndActive.w);
    if (activeWeight <= 1.0e-4 ||
        (fluidUniforms.featureFlagsAndParticleCounters.x & unifiedFluidFlagShorelineWaveletsActive) == 0u) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float inverseSpan = max(fluidUniforms.shorelineWaveletOriginSpanAndActive.z, 1.0e-5);
    const float2 localNormalized = (chartPositionMeters - fluidUniforms.shorelineWaveletOriginSpanAndActive.xy) * inverseSpan;
    const float edgeClearance =
        min(min(localNormalized.x, 1.0 - localNormalized.x), min(localNormalized.y, 1.0 - localNormalized.y));
    domainWeightOut = smoothstep(0.02, 0.14, edgeClearance) * activeWeight;
    if (domainWeightOut <= 1.0e-4) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float halfTexel = 0.5 / float(unifiedFluidWaveletFieldCellsPerSide);
    const float2 clampedCoordinate =
        clamp(localNormalized, float2(halfTexel, halfTexel), float2(1.0 - halfTexel, 1.0 - halfTexel));
    return shorelineWaveletFieldTexture.SampleLevel(clampedCoordinate, 0.0) * domainWeightOut;
}

// Evaluates combined live fluid surface slope (dEta/dx, dEta/dz) at chartPositionMeters from #724 Shoreline Wavelets +
// JONSWAP chop/swell + velocity-advected flow ripples for analytic Jacobian refractive caustics & underwater shafts.
float2 evaluateCombinedCausticSurfaceSlopeChart(
    Sampler2D oceanWaveSwellTexture, Sampler2D oceanWaveChopTexture, Sampler2D shorelineWaveletFieldTexture,
    PlanetSurfaceUniforms surfaceUniforms, UnifiedFluidSamplingUniforms fluidUniforms, float2 chartPositionMeters,
    float localFluidDepthMeters, float localWaveExposure, float localFlowSpeedMetersPerSecond
) {
    float2 totalSlopeChart = float2(0.0, 0.0);

    // 1. #724 Shoreline Water Surface Wavelets (physically refracted/diffracted nearshore waves).
    float waveletDomainWeight = 0.0;
    const float4 waveletSample = sampleShorelineWaveletField(
        shorelineWaveletFieldTexture, fluidUniforms, chartPositionMeters, waveletDomainWeight);
    totalSlopeChart += waveletSample.yz;

    // 2. Active JONSWAP ocean swell & chop wave slopes projected onto chart axes.
    const OceanWaveFieldUniforms waveField = surfaceUniforms.oceanWaveField;
    const float clampedExposure = saturate(localWaveExposure);
    if (waveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5 && clampedExposure > 1.0e-4) {
        const float swellAmplitudeMeters = waveField.faceHorizontalWorldAndSwellAmplitudeMeters.w;
        const float chopAmplitudeMeters = waveField.faceVerticalWorldAndChopAmplitudeMeters.w;
        const float2 scaledSwellCoordinate =
            waveField.chartOriginTilePhaseCoordinates.xy + chartPositionMeters * (1.0 / 256.0) + float2(0.5 / 64.0, 0.5 / 64.0);
        const float2 scaledChopCoordinate =
            waveField.chartOriginTilePhaseCoordinates.zw + chartPositionMeters * (1.0 / 41.3) + float2(0.5 / 64.0, 0.5 / 64.0);
        const float2 scaledCapillaryCoordinate =
            waveField.chartOriginCapillaryPhaseCoordinates.xy + chartPositionMeters * (1.0 / 4.7) + float2(0.5 / 64.0, 0.5 / 64.0);
        const float2 swellSlope = oceanWaveSwellTexture.SampleLevel(scaledSwellCoordinate, 0.0).zw * swellAmplitudeMeters;
        const float2 chopSlope = oceanWaveChopTexture.SampleLevel(scaledChopCoordinate, 0.0).zw * chopAmplitudeMeters;
        const float2 capillarySlope =
            oceanWaveChopTexture.SampleLevel(scaledCapillaryCoordinate, 0.0).zw * (chopAmplitudeMeters * 1.45);
        totalSlopeChart += (swellSlope + chopSlope + capillarySlope) * clampedExposure;
    }

    // 3. Flowing river/stream Lagrangian capillary wavelets (crystal-clear mountain rivers with exposure == 0).
    if (localFlowSpeedMetersPerSecond > 0.05) {
        const float elapsedSeconds = max(fluidUniforms.fluidTimeCycleRefractiveAndDispersion.x,
                                         surfaceUniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x);
        const float flowStrength = saturate(smoothstep(0.05, 1.40, localFlowSpeedMetersPerSecond));
        const float2 advectedCoordinate =
            chartPositionMeters * 1.65 - float2(elapsedSeconds * localFlowSpeedMetersPerSecond * 0.7,
                                                elapsedSeconds * 0.45);
        const float phaseA = advectedCoordinate.x * 1.9 + advectedCoordinate.y * 1.3;
        const float phaseB = advectedCoordinate.x * -1.4 + advectedCoordinate.y * 2.3 + elapsedSeconds * 1.7;
        const float2 riverRippleSlope = float2(cos(phaseA) * 1.9 - cos(phaseB) * 1.4,
                                               cos(phaseA) * 1.3 + cos(phaseB) * 2.3) * (0.095 * flowStrength);
        totalSlopeChart += riverRippleSlope;
    }

    // Smoothly attenuate wave slope right at zero depth so shoreline meniscus stays clean.
    return totalSlopeChart * smoothstep(0.01, 0.14, localFluidDepthMeters);
}

// Evaluates a single spectral wavelength's energy-conserving 2x2 ray-mapping Jacobian refractive caustic multiplier:
// C(lambda) = 1 / sqrt(det(I + alpha(lambda) * h * H_eta)^2 + focusFloor^2).
// Flat water (H_eta == 0) returns exact 1.0 (energy conserving).
float evaluateSingleChannelJacobianCausticMultiplier(
    Sampler2D oceanWaveSwellTexture, Sampler2D oceanWaveChopTexture, Sampler2D shorelineWaveletFieldTexture,
    PlanetSurfaceUniforms surfaceUniforms, UnifiedFluidSamplingUniforms fluidUniforms, float2 surfaceInterceptChartMeters,
    float submergedDepthMeters, float refractedDownwardCosine, float channelRefractiveIndex,
    float solarAngularDiameterRadians, float localWaveExposure, float localFlowSpeedMetersPerSecond
) {
    const float safeRefractiveIndex = max(channelRefractiveIndex, 1.01);
    const float safeDownwardCosine = max(refractedDownwardCosine, 0.22);
    const float finiteDifferenceStepMeters = clamp(0.18 + 0.045 * submergedDepthMeters, 0.18, 0.85);
    const float inverseTwoStep = 0.5 / finiteDifferenceStepMeters;

    const float2 slopeEastPlus = evaluateCombinedCausticSurfaceSlopeChart(
        oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms, fluidUniforms,
        surfaceInterceptChartMeters + float2(finiteDifferenceStepMeters, 0.0), submergedDepthMeters, localWaveExposure,
        localFlowSpeedMetersPerSecond);
    const float2 slopeEastMinus = evaluateCombinedCausticSurfaceSlopeChart(
        oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms, fluidUniforms,
        surfaceInterceptChartMeters - float2(finiteDifferenceStepMeters, 0.0), submergedDepthMeters, localWaveExposure,
        localFlowSpeedMetersPerSecond);
    const float2 slopeSouthPlus = evaluateCombinedCausticSurfaceSlopeChart(
        oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms, fluidUniforms,
        surfaceInterceptChartMeters + float2(0.0, finiteDifferenceStepMeters), submergedDepthMeters, localWaveExposure,
        localFlowSpeedMetersPerSecond);
    const float2 slopeSouthMinus = evaluateCombinedCausticSurfaceSlopeChart(
        oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms, fluidUniforms,
        surfaceInterceptChartMeters - float2(0.0, finiteDifferenceStepMeters), submergedDepthMeters, localWaveExposure,
        localFlowSpeedMetersPerSecond);

    const float secondDerivativeEastEast = (slopeEastPlus.x - slopeEastMinus.x) * inverseTwoStep;
    const float secondDerivativeEastSouth =
        0.5 * ((slopeEastPlus.y - slopeEastMinus.y) + (slopeSouthPlus.x - slopeSouthMinus.x)) * inverseTwoStep;
    const float secondDerivativeSouthSouth = (slopeSouthPlus.y - slopeSouthMinus.y) * inverseTwoStep;

    const float deflectionScale =
        ((1.0 - (1.0 / safeRefractiveIndex)) / safeDownwardCosine) * submergedDepthMeters * 2.4;
    const float jacobian00 = 1.0 + deflectionScale * secondDerivativeEastEast;
    const float jacobian01 = deflectionScale * secondDerivativeEastSouth;
    const float jacobian11 = 1.0 + deflectionScale * secondDerivativeSouthSouth;
    const float determinant = jacobian00 * jacobian11 - jacobian01 * jacobian01;

    const float focusFloor =
        clamp(0.22 + 0.45 * solarAngularDiameterRadians * submergedDepthMeters, 0.22, 0.72);
    const float regularizedDeterminant = sqrt(determinant * determinant + focusFloor * focusFloor);
    const float flatNormalization = sqrt(1.0 + focusFloor * focusFloor);
    return clamp(flatNormalization / max(regularizedDeterminant, focusFloor), 0.35, 3.0);
}

// Evaluates full RGB chromatic-dispersed Jacobian refractive caustic multiplier (Daimon & Masumura 2007).
float3 evaluateChromaticRefractiveCausticsRgb(
    Sampler2D oceanWaveSwellTexture, Sampler2D oceanWaveChopTexture, Sampler2D shorelineWaveletFieldTexture,
    PlanetSurfaceUniforms surfaceUniforms, UnifiedFluidSamplingUniforms fluidUniforms, float2 seabedChartMeters,
    float submergedDepthMeters, float3 sunDirectionUnit, float3 radialUpUnit, float baseRefractiveIndex,
    float chromaticDispersionHalfSpread, float solarAngularDiameterRadians, float localWaveExposure,
    float localFlowSpeedMetersPerSecond
) {
    if (submergedDepthMeters <= 0.02 || (localWaveExposure <= 1.0e-4 && localFlowSpeedMetersPerSecond <= 0.05)) {
        return float3(1.0, 1.0, 1.0);
    }

    const float refractiveIndices[3] = {
        max(baseRefractiveIndex - chromaticDispersionHalfSpread, 1.01),
        max(baseRefractiveIndex, 1.01),
        max(baseRefractiveIndex + chromaticDispersionHalfSpread, 1.01),
    };

    float causticChannels[3];
    [unroll]
    for (uint channelIndex = 0u; channelIndex < 3u; ++channelIndex) {
        const float channelIndexValue = refractiveIndices[channelIndex];
        const float3 refractedLight = refract(-sunDirectionUnit, radialUpUnit, 1.0 / channelIndexValue);
        const float3 refractedUnit =
            dot(refractedLight, refractedLight) > 1.0e-6 ? normalize(refractedLight) : -radialUpUnit;
        const float downwardCosine = max(-dot(refractedUnit, radialUpUnit), 0.22);
        // Project backward from submerged seabed point along refracted solar ray to surface intercept point.
        const float2 surfaceInterceptChart =
            seabedChartMeters - (submergedDepthMeters / downwardCosine) * refractedUnit.xz;
        causticChannels[channelIndex] = evaluateSingleChannelJacobianCausticMultiplier(
            oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms, fluidUniforms,
            surfaceInterceptChart, submergedDepthMeters, downwardCosine, channelIndexValue, solarAngularDiameterRadians,
            localWaveExposure, localFlowSpeedMetersPerSecond);
    }
    return float3(causticChannels[0], causticChannels[1], causticChannels[2]);
}
