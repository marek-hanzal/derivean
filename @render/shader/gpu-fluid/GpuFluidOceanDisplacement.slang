// Deterministic 3D two-scale JONSWAP + Stokes 2nd-order + bounded trochoidal crest-pinching vertex wave displacement.
// Uses purely camera-distance-based Nyquist attenuation (never tile edge size) and planet-fixed conformal stereographic
// coordinates so independent adjacent tiles at 1:1 or 2:1 LOD boundaries evaluate bitwise-identical border positions.
// References: Hasselmann et al. (1973); Stokes (1847); Gerstner (1809); Meylan et al. (2014) (docs/credits.md).
#pragma once

#include "gpu-fluid/GpuFluidCommon.slang"
#include "world/OceanWaveFieldUniforms.slang"
#include "world/SurfaceWaterWaveFrame.slang"

static const float vertexWaveSwellPatchLengthMeters = 256.0;
static const float vertexWaveChopPatchLengthMeters = 41.3;
static const float vertexWaveHalfTexelOffset = 0.5 / 64.0;

ArchetypeFluidVertexOutput buildDisplacedTranslucentFluidVertexOutput(
    Sampler2D oceanWaveSwellFieldTexture, Sampler2D oceanWaveChopFieldTexture,
    float4 chartPositionAndDepthMeters, float4 chartNormalAndTemperatureKelvin,
    float4 meltIcePresenceAndVelocity, float4 opticalAbsorptionAndCrustSkin,
    float4 oceanWaveStateAndDirectionChart, PlanetSurfaceUniforms uniforms, float skirtDropMeters = 0.0,
    float4 flowDynamicsChannels = float4(0.0, 0.0, 0.0, 0.5), float estuaryPlumeTurbidity = 0.0,
    float terrestrialFluidFraction = 0.0, float shorelineWaveletElevationMeters = 0.0
) {
    const float2 baseChartMeters = chartPositionAndDepthMeters.xz;
    const float stillWaterElevationMeters = chartPositionAndDepthMeters.y;
    const float fluidDepthMeters = max(chartPositionAndDepthMeters.w, 0.0);
    const float iceCoverFraction = saturate(meltIcePresenceAndVelocity.y);
    const float fluidPresence = saturate(meltIcePresenceAndVelocity.z);
    const float vertexSignificantWaveHeightMeters = max(oceanWaveStateAndDirectionChart.x, 0.0);

    const float3 chartNormalRaw = chartNormalAndTemperatureKelvin.xyz;
    const float chartNormalLength = length(chartNormalRaw);
    const float3 chartUnitNormal =
        chartNormalLength > 1.0e-5 ? (chartNormalRaw / chartNormalLength) : float3(0.0, 1.0, 0.0);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const ArchetypeFluidGnomonicProjection baseProjection =
        evaluateArchetypeFluidGnomonicProjection(baseChartMeters, stillWaterElevationMeters, uniforms.eyeMetersAndRadius);
    const float baseEyeDistanceMeters = length(baseProjection.eyeRelativePointMeters);

    const OceanWaveFieldUniforms waveField = uniforms.oceanWaveField;
    const float fieldWaveActive = waveField.elapsedSecondsWaveHeightIceDampingAndActive.w;
    const float fieldSignificantWaveHeightMeters = max(waveField.elapsedSecondsWaveHeightIceDampingAndActive.y, 1.0e-4);
    const float localWaveHeightRatio =
        vertexSignificantWaveHeightMeters > 1.0e-4
            ? clamp(vertexSignificantWaveHeightMeters / fieldSignificantWaveHeightMeters, 0.0, 2.0)
            : 0.0;
    const float depthWaveDamping = smoothstep(0.05, 2.40, fluidDepthMeters);
    const float iceWaveDamping = 1.0 - smoothstep(0.18, 0.88, iceCoverFraction);
    const float presenceWaveDamping = smoothstep(0.10, 0.95, fluidPresence);
    const float localWaveExposure = saturate(localWaveHeightRatio) * depthWaveDamping * iceWaveDamping * presenceWaveDamping;
    const float localWaveAmplitudeScale = localWaveHeightRatio * depthWaveDamping * iceWaveDamping * presenceWaveDamping;
    const float effectiveWaveHeightMeters =
        max(vertexSignificantWaveHeightMeters, fieldSignificantWaveHeightMeters * localWaveHeightRatio) *
        depthWaveDamping * iceWaveDamping;

    float verticalDisplacementMeters = 0.0;
    float2 horizontalDisplacementChartMeters = float2(0.0, 0.0);
    float waveSteepnessSignal = 0.0;

    if (fieldWaveActive > 0.5 && localWaveAmplitudeScale > 1.0e-4) {
        const float3 originWorldUnit = normalize(uniforms.chartUpWorldAndReserved.xyz);
        const float3 chordDisplacementMeters = computeOceanWaveUnitSphereChordDisplacement(
            baseProjection.projectedPointMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, originWorldUnit);

        const float3 faceNormalWorld = waveField.faceNormalWorldAndScaledRadiusMeters.xyz;
        const float3 faceHorizontalWorld = waveField.faceHorizontalWorldAndSwellAmplitudeMeters.xyz;
        const float3 faceVerticalWorld = waveField.faceVerticalWorldAndChopAmplitudeMeters.xyz;
        const float stereographicRatio = waveField.faceNormalWorldAndScaledRadiusMeters.w / planetRadiusMeters;

        const float originDenominator = max(1.0 + dot(originWorldUnit, faceNormalWorld), 0.25);
        const float originHorizontalProjection = dot(originWorldUnit, faceHorizontalWorld);
        const float originVerticalProjection = dot(originWorldUnit, faceVerticalWorld);
        const float deltaNormalMeters = dot(chordDisplacementMeters, faceNormalWorld);
        const float surfaceDenominator = max(originDenominator + deltaNormalMeters / planetRadiusMeters, 0.25);
        const float differentialScale = stereographicRatio / (originDenominator * surfaceDenominator);

        const float2 deltaStereographicMeters = float2(
            originDenominator * dot(chordDisplacementMeters, faceHorizontalWorld) -
                originHorizontalProjection * deltaNormalMeters,
            originDenominator * dot(chordDisplacementMeters, faceVerticalWorld) -
                originVerticalProjection * deltaNormalMeters
        ) * differentialScale;

        const float2 halfTexelShift = float2(vertexWaveHalfTexelOffset, vertexWaveHalfTexelOffset);
        const float2 swellTextureCoordinates =
            waveField.chartOriginTilePhaseCoordinates.xy +
            deltaStereographicMeters / vertexWaveSwellPatchLengthMeters + halfTexelShift;
        const float2 chopTextureCoordinates =
            waveField.chartOriginTilePhaseCoordinates.zw +
            deltaStereographicMeters / vertexWaveChopPatchLengthMeters + halfTexelShift;

        const float4 swellSample = oceanWaveSwellFieldTexture.SampleLevel(swellTextureCoordinates, 0.0);
        const float4 chopSample = oceanWaveChopFieldTexture.SampleLevel(chopTextureCoordinates, 0.0);

        // Pure camera-distance Nyquist attenuation (independent of tile edge size so 2:1 shared edges match bit-for-bit).
        const float chopVertexWeight = 1.0 - smoothstep(140.0, 460.0, baseEyeDistanceMeters);
        const float swellVertexWeight = 1.0 - smoothstep(950.0, 3400.0, baseEyeDistanceMeters);
        const float swellAmplitudeMeters =
            waveField.faceHorizontalWorldAndSwellAmplitudeMeters.w * swellVertexWeight * localWaveAmplitudeScale;
        const float chopAmplitudeMeters =
            waveField.faceVerticalWorldAndChopAmplitudeMeters.w * chopVertexWeight * localWaveAmplitudeScale;

        const float linearElevationMeters = swellAmplitudeMeters * swellSample.x + chopAmplitudeMeters * chopSample.x;
        const float hilbertConjugateMeters = swellAmplitudeMeters * swellSample.y + chopAmplitudeMeters * chopSample.y;
        const float stokesSteepness = waveField.stokesSteepnessCapillaryAndSlopeVariances.x;
        const float stokesSecondOrderMeters =
            stokesSteepness * (linearElevationMeters * linearElevationMeters - hilbertConjugateMeters * hilbertConjugateMeters);

        const float minimumTroughMeters = -0.45 * fluidDepthMeters;
        const float maximumCrestMeters = max(0.75 * effectiveWaveHeightMeters, 0.35);
        verticalDisplacementMeters = clamp(linearElevationMeters + stokesSecondOrderMeters,
                                           minimumTroughMeters, maximumCrestMeters);

        const float2 totalStereographicSlope =
            swellSample.zw * swellAmplitudeMeters + chopSample.zw * chopAmplitudeMeters;
        waveSteepnessSignal = length(totalStereographicSlope);

        // Bounded trochoidal crest-pinching horizontal shift (pulls vertices gently toward crests without self-folding).
        const float3 horizontalWorldShift =
            totalStereographicSlope.x * faceHorizontalWorld + totalStereographicSlope.y * faceVerticalWorld;
        const float2 chartSlopeDirection = float2(
            dot(horizontalWorldShift, uniforms.chartEastWorldAndReserved.xyz),
            dot(horizontalWorldShift, uniforms.chartSouthWorldAndReserved.xyz));
        const float maximumHorizontalShiftMeters = min(0.32 * max(effectiveWaveHeightMeters, 0.25), 0.32 * fluidDepthMeters);
        const float2 rawHorizontalShiftMeters = chartSlopeDirection * (0.45 * max(effectiveWaveHeightMeters, 0.25));
        const float rawHorizontalLength = length(rawHorizontalShiftMeters);
        horizontalDisplacementChartMeters =
            rawHorizontalLength > maximumHorizontalShiftMeters && rawHorizontalLength > 1.0e-5
                ? (rawHorizontalShiftMeters * (maximumHorizontalShiftMeters / rawHorizontalLength))
                : rawHorizontalShiftMeters;
    }

    // Add #724 Jeschke & Wojtan shoreline wavelet vertical elevation strictly gated by localWaveExposure so
    // sheltered coves and sea-ice retain exact 0.0 displacement while shallow coasts exhibit smooth wave refraction.
    const float coastalWaveletWeight =
        saturate(localWaveHeightRatio) * iceWaveDamping * presenceWaveDamping *
        (1.0 - smoothstep(140.0, 380.0, baseEyeDistanceMeters));
    if (coastalWaveletWeight > 1.0e-4 && abs(shorelineWaveletElevationMeters) > 1.0e-5) {
        const float minimumTroughMeters = -0.45 * fluidDepthMeters;
        const float maximumCrestMeters = max(0.75 * max(effectiveWaveHeightMeters, 0.45), 0.35);
        verticalDisplacementMeters = clamp(
            verticalDisplacementMeters + shorelineWaveletElevationMeters * coastalWaveletWeight,
            minimumTroughMeters, maximumCrestMeters);
    }

    const float2 displacedChartMeters = baseChartMeters + horizontalDisplacementChartMeters;
    const float displacedElevationMeters = stillWaterElevationMeters + verticalDisplacementMeters;
    const float projectedElevationMeters = displacedElevationMeters - max(skirtDropMeters, 0.0);
    const ArchetypeFluidGnomonicProjection displacedProjection =
        evaluateArchetypeFluidGnomonicProjection(displacedChartMeters, projectedElevationMeters, uniforms.eyeMetersAndRadius);
    const float3 curvedNormalUnit = normalize(
        chartUnitNormal.x * displacedProjection.eastTangentUnit +
        chartUnitNormal.y * displacedProjection.outwardUnit +
        chartUnitNormal.z * displacedProjection.southTangentUnit);

    ArchetypeFluidVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(displacedProjection.eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(baseChartMeters.x, displacedElevationMeters, baseChartMeters.y);
    output.surfaceOffsetFromEyeMeters = displacedProjection.eyeRelativePointMeters;
    output.fluidStateChannels = float4(
        fluidDepthMeters, chartNormalAndTemperatureKelvin.w,
        saturate(meltIcePresenceAndVelocity.x), iceCoverFraction);
    output.opticalAbsorptionAndPresence = float4(
        max(opticalAbsorptionAndCrustSkin.xyz, float3(0.0, 0.0, 0.0)), fluidPresence);
    output.crustVelocityAndBedElevation = float4(
        saturate(opticalAbsorptionAndCrustSkin.w), max(meltIcePresenceAndVelocity.w, 0.0),
        stillWaterElevationMeters - fluidDepthMeters, max(oceanWaveStateAndDirectionChart.y, 0.0));
    output.oceanWaveDisplacementAndState = float4(
        verticalDisplacementMeters, localWaveExposure, effectiveWaveHeightMeters, waveSteepnessSignal);
    output.dominantWaveDirectionAndEstuary = float4(
        oceanWaveStateAndDirectionChart.zw, saturate(estuaryPlumeTurbidity), saturate(terrestrialFluidFraction));
    output.flowDynamicsChannels = saturate(flowDynamicsChannels);
    return output;
}
