// Shared GPU instance uniform block, vertex transform evaluator, and deterministic seed helpers for
// hardware-instanced procedural micro-clutter (categories 1U..6U), shared bit-for-bit across shadow cascades,
// Visibility Buffer Pass A rasterization, and Compute Visibility Attribute Resolution.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

struct ArchetypeInstanceBatchUniforms {
    uint firstInstanceOffset;
    uint categoryCode;
    float observerChartEastMeters;
    float observerChartSouthMeters;
    float observerAltitudeMeters;
    float reservedZero;
    float reservedOne;
    float reservedTwo;
};

struct ArchetypeInstanceVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 localObjectPositionMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    nointerpolation float4 linearAlbedoAndRoughness : TEXCOORD3;
    float4 thermalHeightAndOcclusion : TEXCOORD4;
    nointerpolation float2 chartPositionMeters : TEXCOORD5;
    nointerpolation uint categoryCode : TEXCOORD6;
    nointerpolation uint deterministicSeed : TEXCOORD7;
};

struct ArchetypeInstanceEvaluatedVertex {
    float3 eyeRelativeVertexMeters;
    float3 worldCurvedNormal;
    float3 localObjectPositionMeters;
    float4 linearAlbedoAndRoughness;
    float4 thermalHeightAndOcclusion;
    float2 anchorChartMeters;
    uint categoryCode;
    uint deterministicSeed;
    bool culledByDistanceFade;
};

float evaluateInstanceHashUnitFloat(uint seedBits, uint saltBits) {
    uint state = (seedBits ^ saltBits) * 747796405u + 2891336453u;
    const uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    const uint hashed = (word >> 22u) ^ word;
    return float(hashed & 0x00FFFFFFu) * (1.0 / 16777216.0);
}

ArchetypeInstanceEvaluatedVertex evaluateArchetypeInstanceVertexTransform(
    PlanetSurfaceUniforms uniforms, float2 observerChartMeters, float observerAltitudeMeters, uint overrideCategoryCode,
    float4 chartPositionElevationAndScale, float4 surfaceNormalAndYaw, float4 linearAlbedoAndRoughness,
    float4 temperatureSeedAndFadeParameters, float4 localPositionAndHeightFraction, float4 localNormalAndOcclusion
) {
    ArchetypeInstanceEvaluatedVertex result = (ArchetypeInstanceEvaluatedVertex)0;

    const float2 anchorChartMeters = chartPositionElevationAndScale.xz;
    float anchorElevationMeters = chartPositionElevationAndScale.y;
    const float baseScaleMeters = max(chartPositionElevationAndScale.w, 0.0);
    float3 surfaceNormalChart = normalize(surfaceNormalAndYaw.xyz);
    const float yawRadians = surfaceNormalAndYaw.w;

    const uint packedCategoryAndSeedBits = asuint(temperatureSeedAndFadeParameters.y);
    const uint categoryCode =
        overrideCategoryCode != 0u ? overrideCategoryCode : ((packedCategoryAndSeedBits >> 24u) & 0x0Fu);
    const uint deterministicSeed = packedCategoryAndSeedBits & 0x00FFFFFFu;

    const float2 horizontalDeltaMeters = anchorChartMeters - observerChartMeters;
    const float safeObserverAltitudeMeters = max(observerAltitudeMeters, 0.0);
    const float observerDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + safeObserverAltitudeMeters * safeObserverAltitudeMeters);
    const float fadeStartMeters = temperatureSeedAndFadeParameters.z;
    const float fadeEndMeters = max(temperatureSeedAndFadeParameters.w, fadeStartMeters + 1.0);
    const float distanceFadeFactor = 1.0 - smoothstep(fadeStartMeters, fadeEndMeters, observerDistanceMeters);
    const float effectiveScaleMeters = baseScaleMeters * distanceFadeFactor;
    if (effectiveScaleMeters <= 1.0e-5) {
        result.culledByDistanceFade = true;
        result.categoryCode = categoryCode;
        result.deterministicSeed = deterministicSeed;
        return result;
    }

    const float liveElapsedSeconds = max(uniforms.solarIrradianceAndLightingOptions.y, 0.0);
    if (categoryCode == 1u && liveElapsedSeconds > 0.0) {
        const float heaveDistanceFade = 1.0 - smoothstep(260.0, 1400.0, observerDistanceMeters);
        if (heaveDistanceFade > 1.0e-3) {
            const float2 phaseOriginMeters =
                anchorChartMeters + float2(uniforms.surfaceGrid.xy) / max(float(uniforms.surfaceGrid.z), 1.0);
            const float wavePhaseA =
                phaseOriginMeters.x * 0.048 + phaseOriginMeters.y * 0.031 - liveElapsedSeconds * 0.42;
            const float wavePhaseB =
                phaseOriginMeters.x * -0.029 + phaseOriginMeters.y * 0.056 + liveElapsedSeconds * 0.31;
            const float wavePhaseC =
                phaseOriginMeters.x * 0.115 + phaseOriginMeters.y * -0.088 - liveElapsedSeconds * 0.68;
            const float heaveMeters =
                (0.24 * sin(wavePhaseA) + 0.18 * sin(wavePhaseB) + 0.09 * sin(wavePhaseC)) * heaveDistanceFade;
            const float slopeEast =
                (0.24 * 0.048 * cos(wavePhaseA) - 0.18 * 0.029 * cos(wavePhaseB) + 0.09 * 0.115 * cos(wavePhaseC)) *
                heaveDistanceFade;
            const float slopeSouth =
                (0.24 * 0.031 * cos(wavePhaseA) + 0.18 * 0.056 * cos(wavePhaseB) - 0.09 * 0.088 * cos(wavePhaseC)) *
                heaveDistanceFade;
            anchorElevationMeters += heaveMeters;
            surfaceNormalChart = normalize(surfaceNormalChart + float3(-slopeEast, 0.0, -slopeSouth));
        }
    }

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = anchorChartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    const float3 outward = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    const float3 anchorEyeRelativeMeters = float3(
        (anchorChartMeters.x + scaledChart.x * anchorElevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.x,
        (anchorElevationMeters - uniforms.eyeMetersAndRadius.y) - (planetRadiusMeters + anchorElevationMeters) * radialDropFactor,
        (anchorChartMeters.y + scaledChart.y * anchorElevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.z);

    const float3 chartEastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 chartSouthTangent = normalize(cross(chartEastTangent, outward));
    const float3 curvedSurfaceUp = normalize(
        surfaceNormalChart.x * chartEastTangent +
        surfaceNormalChart.y * outward +
        surfaceNormalChart.z * chartSouthTangent);

    const float3 yawedEast = cos(yawRadians) * chartEastTangent + sin(yawRadians) * chartSouthTangent;
    float3 projectedRight = yawedEast - curvedSurfaceUp * dot(yawedEast, curvedSurfaceUp);
    if (dot(projectedRight, projectedRight) <= 1.0e-6) {
        projectedRight = chartSouthTangent - curvedSurfaceUp * dot(chartSouthTangent, curvedSurfaceUp);
    }
    const float3 instanceRight = normalize(projectedRight);
    const float3 instanceForward = normalize(cross(instanceRight, curvedSurfaceUp));

    const float3 anisotropicFactor = float3(
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x1A2B3C4Du),
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x2B3C4D5Eu),
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x3C4D5E6Fu));
    const float3 scaledLocalPositionMeters =
        localPositionAndHeightFraction.xyz * (anisotropicFactor * effectiveScaleMeters);

    float3 windDisplacementMeters = float3(0.0, 0.0, 0.0);
    const float vertexHeightFraction = saturate(localPositionAndHeightFraction.w);
    if (categoryCode == 6u && effectiveScaleMeters > 1.0e-4) {
        const float seedPhase = evaluateInstanceHashUnitFloat(deterministicSeed, 0x71D4E29Au) * 6.2831853;
        const float gustPhase = dot(anchorChartMeters, float2(0.24, 0.17)) + seedPhase + liveElapsedSeconds * 1.65;
        const float flutterPhase =
            dot(anchorChartMeters, float2(-0.51, 0.43)) + seedPhase * 1.7 + liveElapsedSeconds * 3.35;
        const float heightWeight = vertexHeightFraction * vertexHeightFraction;
        const float swayEast = (0.11 * sin(gustPhase) + 0.035 * sin(flutterPhase)) * effectiveScaleMeters * heightWeight;
        const float swaySouth =
            (0.08 * cos(gustPhase * 0.85) + 0.030 * cos(flutterPhase)) * effectiveScaleMeters * heightWeight;
        const float bendDrop = -0.35 * (swayEast * swayEast + swaySouth * swaySouth) / max(effectiveScaleMeters, 0.1);
        windDisplacementMeters =
            chartEastTangent * swayEast + chartSouthTangent * swaySouth + curvedSurfaceUp * bendDrop;
    }

    const float3 curvedVertexOffsetMeters =
        scaledLocalPositionMeters.x * instanceRight +
        scaledLocalPositionMeters.y * curvedSurfaceUp +
        scaledLocalPositionMeters.z * instanceForward +
        windDisplacementMeters;

    const float3 inverseAnisotropicNormal = localNormalAndOcclusion.xyz / anisotropicFactor;
    const float3 curvedVertexNormal = normalize(
        inverseAnisotropicNormal.x * instanceRight +
        inverseAnisotropicNormal.y * curvedSurfaceUp +
        inverseAnisotropicNormal.z * instanceForward);

    result.eyeRelativeVertexMeters = anchorEyeRelativeMeters + curvedVertexOffsetMeters;
    result.worldCurvedNormal = curvedVertexNormal;
    result.localObjectPositionMeters = scaledLocalPositionMeters;
    result.linearAlbedoAndRoughness = linearAlbedoAndRoughness;
    result.thermalHeightAndOcclusion = float4(
        temperatureSeedAndFadeParameters.x, vertexHeightFraction, saturate(localNormalAndOcclusion.w),
        anchorElevationMeters);
    result.anchorChartMeters = anchorChartMeters;
    result.categoryCode = categoryCode;
    result.deterministicSeed = deterministicSeed;
    result.culledByDistanceFade = false;
    return result;
}
