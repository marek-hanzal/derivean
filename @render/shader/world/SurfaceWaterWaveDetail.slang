// Authoritative CPU-to-GPU far-field two-scale JONSWAP wave normals, wind-driven gravity-capillary micro-ripples,
// and distance-preserving Toksvig slope-variance transfer into microfacet roughness.
// References: Hasselmann et al. (1973); Hasselmann, Dunckel & Ewing (1980); Cox & Munk (1954);
// Elfouhaily et al. (1997); Toksvig (2005); Stokes (1847) (docs/credits.md).
#pragma once

#include "world/OceanWaveFieldUniforms.slang"

static const float oceanWaveSwellPatchLengthMeters = 256.0;
static const float oceanWaveChopPatchLengthMeters = 41.3;
static const float oceanWaveHalfTexelOffset = 0.5 / 64.0;
static const float oceanWavePrimaryCapillaryPatchMeters = 4.7;
static const float oceanWaveSecondaryCapillaryPatchMeters = 1.65;

// Quintic Hermite fade matching SampleDynamicFlowCell.cpp edgeBlendMargin identically for a 0.000 m seam at 168..192 m.
float evaluateQuinticHermiteFade(float edgeStartMeters, float edgeEndMeters, float radialDistanceMeters) {
    if (edgeEndMeters <= 0.0 || radialDistanceMeters >= edgeEndMeters) {
        return 0.0;
    }
    if (edgeEndMeters <= edgeStartMeters || radialDistanceMeters <= edgeStartMeters) {
        return 1.0;
    }
    const float normalizedClearance =
        saturate((edgeEndMeters - radialDistanceMeters) / (edgeEndMeters - edgeStartMeters));
    return normalizedClearance * normalizedClearance * normalizedClearance *
           (10.0 - 15.0 * normalizedClearance + 6.0 * normalizedClearance * normalizedClearance);
}

float2 rotateTwoDimensionalVector(float2 vector, float cosineAngle, float sineAngle) {
    return float2(
        vector.x * cosineAngle - vector.y * sineAngle,
        vector.x * sineAngle + vector.y * cosineAngle
    );
}

// Evaluates the authoritative GPU liquid-water normal and unresolved Toksvig slope variance from the uploaded 64x64
// CPU JONSWAP swell & chop tiles. Inside the active local-flow disk (0..168 m), the CPU mesh owns swell/chop geometry
// and GPU adds only unresolved wind-driven gravity-capillary ripples; across 168..192 m, GPU far-field JONSWAP slopes
// smoothly take over identically to the horizon while sub-pixel wave variance transfers into GGX effective roughness.
float3 evaluateOceanWaveSurfaceNormalAndVariance(
    Sampler2D swellFieldTexture,
    Sampler2D chopFieldTexture,
    OceanWaveFieldUniforms waveField,
    float3 baseSurfaceNormalUnit,
    float3 radialUpUnit,
    float3 viewDirectionUnit,
    float3 surfacePointChartMeters,
    float eyeDistanceMeters,
    float planetRadiusMeters,
    float3 chartEastWorldUnit,
    float3 chartUpWorldUnit,
    float3 chartSouthWorldUnit,
    out float unresolvedSlopeVarianceOut
) {
    if (waveField.elapsedSecondsWaveHeightIceDampingAndActive.w < 0.5) {
        unresolvedSlopeVarianceOut = 0.0015;
        return baseSurfaceNormalUnit;
    }

    const float safePlanetRadiusMeters = max(planetRadiusMeters, 1.0);
    const float3 pointWorldMeters = surfacePointChartMeters.x * chartEastWorldUnit +
                                    surfacePointChartMeters.y * chartUpWorldUnit +
                                    surfacePointChartMeters.z * chartSouthWorldUnit;
    const float3 originWorldUnit = normalize(chartUpWorldUnit);
    // Exact elevation-invariant unit-sphere chord displacement relative to explorer.up (sub-millimeter float32 precision
    // at any ocean basin or highland sea elevation h != 0, eliminating (h / R) * d phase drift and rebase jumps).
    const float radialOffsetMeters = dot(pointWorldMeters, originWorldUnit);
    const float3 rawTangentMeters = pointWorldMeters - radialOffsetMeters * originWorldUnit;
    const float scaledRadial = 1.0 + radialOffsetMeters / safePlanetRadiusMeters;
    const float scaledTangent = length(rawTangentMeters) / safePlanetRadiusMeters;
    const float inverseRadiusScale = rsqrt(max(scaledRadial * scaledRadial + scaledTangent * scaledTangent, 1.0e-6));
    const float3 tangentDisplacementMeters = rawTangentMeters * inverseRadiusScale;
    const float tangentLengthSquared = dot(tangentDisplacementMeters, tangentDisplacementMeters);
    const float normalizedTangentSquared =
        min(tangentLengthSquared / (safePlanetRadiusMeters * safePlanetRadiusMeters), 0.25);
    const float radialSagMeters =
        tangentLengthSquared / (safePlanetRadiusMeters * (1.0 + sqrt(max(1.0 - normalizedTangentSquared, 1.0e-4))));
    const float3 chordDisplacementMeters = tangentDisplacementMeters - radialSagMeters * originWorldUnit;

    const float3 faceNormalWorld = waveField.faceNormalWorldAndScaledRadiusMeters.xyz;
    const float3 faceHorizontalWorld = waveField.faceHorizontalWorldAndSwellAmplitudeMeters.xyz;
    const float3 faceVerticalWorld = waveField.faceVerticalWorldAndChopAmplitudeMeters.xyz;
    const float stereographicRatio = waveField.faceNormalWorldAndScaledRadiusMeters.w / safePlanetRadiusMeters;

    const float originDenominator = max(1.0 + dot(originWorldUnit, faceNormalWorld), 0.25);
    const float originHorizontalProjection = dot(originWorldUnit, faceHorizontalWorld);
    const float originVerticalProjection = dot(originWorldUnit, faceVerticalWorld);
    const float deltaNormalMeters = dot(chordDisplacementMeters, faceNormalWorld);
    const float surfaceDenominator = max(originDenominator + deltaNormalMeters / safePlanetRadiusMeters, 0.25);
    const float differentialScale = stereographicRatio / (originDenominator * surfaceDenominator);

    const float2 deltaStereographicMeters = float2(
        originDenominator * dot(chordDisplacementMeters, faceHorizontalWorld) -
            originHorizontalProjection * deltaNormalMeters,
        originDenominator * dot(chordDisplacementMeters, faceVerticalWorld) -
            originVerticalProjection * deltaNormalMeters
    ) * differentialScale;

    const float2 halfTexelShift = float2(oceanWaveHalfTexelOffset, oceanWaveHalfTexelOffset);
    const float2 swellCoordinates = waveField.chartOriginTilePhaseCoordinates.xy +
                                    deltaStereographicMeters / oceanWaveSwellPatchLengthMeters + halfTexelShift;
    const float2 chopCoordinates = waveField.chartOriginTilePhaseCoordinates.zw +
                                   deltaStereographicMeters / oceanWaveChopPatchLengthMeters + halfTexelShift;
    const float4 swellSample = swellFieldTexture.SampleLevel(swellCoordinates, 0.0);
    const float4 chopSample = chopFieldTexture.SampleLevel(chopCoordinates, 0.0);

    const float swellAmplitudeMeters = waveField.faceHorizontalWorldAndSwellAmplitudeMeters.w;
    const float chopAmplitudeMeters = waveField.faceVerticalWorldAndChopAmplitudeMeters.w;
    const float stokesSteepness = waveField.stokesSteepnessCapillaryAndSlopeVariances.x;
    const float capillarySlopeScale = waveField.stokesSteepnessCapillaryAndSlopeVariances.y;
    const float swellSlopeVariance = max(waveField.stokesSteepnessCapillaryAndSlopeVariances.z, 0.0);
    const float chopSlopeVariance = max(waveField.stokesSteepnessCapillaryAndSlopeVariances.w, 0.0);

    // Elevation-invariant unit-sphere chord distance matches CPU projectDirectionOntoLocalFlowPatch identically at any h.
    const float3 referenceSurfaceChartMeters = float3(
        dot(chordDisplacementMeters, chartEastWorldUnit),
        dot(chordDisplacementMeters, chartUpWorldUnit),
        dot(chordDisplacementMeters, chartSouthWorldUnit)
    );
    const float localFlowDistanceMeters =
        length(referenceSurfaceChartMeters - waveField.localFlowCenterChartAndFadeStartMeters.xyz);
    const float cpuMeshWaveBlend = evaluateQuinticHermiteFade(
        waveField.localFlowCenterChartAndFadeStartMeters.w, waveField.dominantWindWorldAndFadeEndMeters.w,
        localFlowDistanceMeters
    );
    // Authoritative swell/chop amplitudes & variances already include Meylan (2014) ice attenuation once; do not damp twice.
    const float farFieldWaveWeight = 1.0 - cpuMeshWaveBlend;

    // Distance-aware anti-aliasing filter footprint so resolved wave bands smoothly transfer into Toksvig roughness.
    const float pixelFootprintMeters = max(eyeDistanceMeters * 0.0014, 0.02);
    const float swellResolveWeight = 1.0 - smoothstep(2.5, 14.0, pixelFootprintMeters);
    const float chopResolveWeight = 1.0 - smoothstep(0.45, 2.8, pixelFootprintMeters);
    const float primaryCapillaryResolveWeight = 1.0 - smoothstep(0.08, 0.55, pixelFootprintMeters);
    const float secondaryCapillaryResolveWeight = 1.0 - smoothstep(0.03, 0.18, pixelFootprintMeters);

    // Narrowband Stokes (1847) 2nd-order crest slope factor (1 + 4 * beta * eta_1) matching CPU sharpened crests.
    const float linearElevationMeters = swellAmplitudeMeters * swellSample.x + chopAmplitudeMeters * chopSample.x;
    const float stokesSlopeBoost = clamp(1.0 + 4.0 * stokesSteepness * linearElevationMeters, 0.55, 1.65);
    float2 totalStereographicSlope = (
        swellSample.zw * (swellAmplitudeMeters * swellResolveWeight) +
        chopSample.zw * (chopAmplitudeMeters * chopResolveWeight)
    ) * (farFieldWaveWeight * stokesSlopeBoost);

    // Wind-driven gravity-capillary micro-ripples synthesized from rotated incommensurate scales of the authoritative
    // directional chop field with double-precision chart-rebase-invariant CPU origin phases (0 when calm or ice-covered).
    float capillaryVarianceUnresolved = capillarySlopeScale * capillarySlopeScale;
    if (capillarySlopeScale > 1.0e-4 && chopAmplitudeMeters > 1.0e-4 && chopSlopeVariance > 1.0e-7) {
        const float normalizedChopRootMeanSquareSlope = max(sqrt(chopSlopeVariance) / chopAmplitudeMeters, 0.05);
        const float inverseChopRootMeanSquareSlope = 1.0 / normalizedChopRootMeanSquareSlope;
        const float2 primaryCapillaryCoordinates =
            waveField.chartOriginCapillaryPhaseCoordinates.xy +
            rotateTwoDimensionalVector(deltaStereographicMeters, 0.92050485, 0.39073113) /
                oceanWavePrimaryCapillaryPatchMeters +
            halfTexelShift;
        const float2 secondaryCapillaryCoordinates =
            waveField.chartOriginCapillaryPhaseCoordinates.zw +
            rotateTwoDimensionalVector(deltaStereographicMeters, 0.85716730, -0.51503807) /
                oceanWaveSecondaryCapillaryPatchMeters +
            halfTexelShift;

        const float2 primaryRawSlope =
            chopFieldTexture.SampleLevel(primaryCapillaryCoordinates, 0.0).zw * inverseChopRootMeanSquareSlope;
        const float2 secondaryRawSlope =
            chopFieldTexture.SampleLevel(secondaryCapillaryCoordinates, 0.0).zw * inverseChopRootMeanSquareSlope;
        const float2 primaryRotatedSlope = rotateTwoDimensionalVector(primaryRawSlope, 0.92050485, -0.39073113);
        const float2 secondaryRotatedSlope = rotateTwoDimensionalVector(secondaryRawSlope, 0.85716730, 0.51503807);

        // Two uncorrelated octaves weighted 0.78 / 0.62 -> sqrt(0.78^2 + 0.62^2) ~= 1.0 exact Cox-Munk variance match.
        totalStereographicSlope +=
            (primaryRotatedSlope * (0.78 * primaryCapillaryResolveWeight) +
             secondaryRotatedSlope * (0.62 * secondaryCapillaryResolveWeight)) *
            capillarySlopeScale;

        const float resolvedCapillaryFraction =
            0.61 * (primaryCapillaryResolveWeight * primaryCapillaryResolveWeight) +
            0.39 * (secondaryCapillaryResolveWeight * secondaryCapillaryResolveWeight);
        capillaryVarianceUnresolved =
            max(1.0 - resolvedCapillaryFraction, 0.0) * (capillarySlopeScale * capillarySlopeScale);
    }

    const float farFieldVarianceWeight = farFieldWaveWeight * farFieldWaveWeight;
    const float farFieldUnresolvedSwellVariance =
        max(1.0 - swellResolveWeight * swellResolveWeight, 0.0) * swellSlopeVariance * farFieldVarianceWeight;
    const float farFieldUnresolvedChopVariance =
        max(1.0 - chopResolveWeight * chopResolveWeight, 0.0) * chopSlopeVariance * farFieldVarianceWeight;
    unresolvedSlopeVarianceOut =
        0.0015 + farFieldUnresolvedSwellVariance + farFieldUnresolvedChopVariance + capillaryVarianceUnresolved;

    const float slopeMagnitude = length(totalStereographicSlope);
    if (slopeMagnitude <= 1.0e-6) {
        return baseSurfaceNormalUnit;
    }
    if (slopeMagnitude > 0.65) {
        totalStereographicSlope *= (0.65 / slopeMagnitude);
    }

    // Exact conformal stereographic tangent gradient pushforward into chart (east, up, south) space.
    const float3 surfaceDirectionWorld = normalize(originWorldUnit + chordDisplacementMeters / safePlanetRadiusMeters);
    const float localDenominator = max(1.0 + dot(surfaceDirectionWorld, faceNormalWorld), 0.25);
    const float localConformalScale = stereographicRatio / localDenominator;
    const float horizontalDotDirection = dot(surfaceDirectionWorld, faceHorizontalWorld);
    const float verticalDotDirection = dot(surfaceDirectionWorld, faceVerticalWorld);
    const float3 faceNormalTangent =
        faceNormalWorld - dot(faceNormalWorld, surfaceDirectionWorld) * surfaceDirectionWorld;
    const float3 gradientHorizontalWorld = localConformalScale * (
        (faceHorizontalWorld - horizontalDotDirection * surfaceDirectionWorld) -
        (horizontalDotDirection / localDenominator) * faceNormalTangent
    );
    const float3 gradientVerticalWorld = localConformalScale * (
        (faceVerticalWorld - verticalDotDirection * surfaceDirectionWorld) -
        (verticalDotDirection / localDenominator) * faceNormalTangent
    );
    const float3 slopeWorld = totalStereographicSlope.x * gradientHorizontalWorld +
                              totalStereographicSlope.y * gradientVerticalWorld;
    const float3 slopeChart = float3(
        dot(slopeWorld, chartEastWorldUnit),
        dot(slopeWorld, chartUpWorldUnit),
        dot(slopeWorld, chartSouthWorldUnit)
    );

    float3 perturbedNormal = normalize(baseSurfaceNormalUnit - slopeChart);
    if (dot(perturbedNormal, radialUpUnit) < 0.25) {
        perturbedNormal = normalize(lerp(perturbedNormal, radialUpUnit, 0.5));
    }
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormal = normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView));
    }
    return perturbedNormal;
}
