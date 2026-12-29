#include "archetype-instances/ArchetypeInstanceCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeInstanceBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer instanceRecords : register(t0, space0);
ByteAddressBuffer baseMeshVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeInstanceBatchUniforms> batchUniforms;
StructuredBuffer<float4> instanceRecords;
StructuredBuffer<float4> baseMeshVertices;
#endif

float4 loadInstanceRecordWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return instanceRecords.Load<float4>(wordIndex * 16u);
#else
    return instanceRecords[wordIndex];
#endif
}

float4 loadBaseMeshVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return baseMeshVertices.Load<float4>(wordIndex * 16u);
#else
    return baseMeshVertices[wordIndex];
#endif
}

// Hardware-instanced vertex pull shader for near-field procedural micro-clutter (categories 1U..6U).
// Uses the exact cancellation-free planetary gnomonic projection from VolumetricTerrainCommon.slang with invariant
// clip positions so shadows, reversed-Z camera depth prepass, and Pass-1 Early-Z match bit-for-bit.
[shader("vertex")]
ArchetypeInstanceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = batchUniforms.firstInstanceOffset + instanceIdentifier;
    const uint recordWordBase = 4u * instanceIndex;
    const float4 chartPositionElevationAndScale = loadInstanceRecordWord(recordWordBase);
    const float4 surfaceNormalAndYaw = loadInstanceRecordWord(recordWordBase + 1u);
    const float4 linearAlbedoAndRoughness = loadInstanceRecordWord(recordWordBase + 2u);
    const float4 temperatureSeedAndFadeParameters = loadInstanceRecordWord(recordWordBase + 3u);

    const uint vertexWordBase = 2u * vertexIdentifier;
    const float4 localPositionAndHeightFraction = loadBaseMeshVertexWord(vertexWordBase);
    const float4 localNormalAndOcclusion = loadBaseMeshVertexWord(vertexWordBase + 1u);

    const float2 anchorChartMeters = chartPositionElevationAndScale.xz;
    float anchorElevationMeters = chartPositionElevationAndScale.y;
    const float baseScaleMeters = max(chartPositionElevationAndScale.w, 0.0);
    float3 surfaceNormalChart = normalize(surfaceNormalAndYaw.xyz);
    const float yawRadians = surfaceNormalAndYaw.w;

    const uint packedCategoryAndSeedBits = asuint(temperatureSeedAndFadeParameters.y);
    const uint categoryCode = batchUniforms.categoryCode != 0u
        ? batchUniforms.categoryCode
        : ((packedCategoryAndSeedBits >> 24u) & 0x0Fu);
    const uint deterministicSeed = packedCategoryAndSeedBits & 0x00FFFFFFu;

    // Observer-fixed 3D chart distance identical across shadow cascades, camera depth prepass, and Pass 1.
    const float2 horizontalDeltaMeters =
        anchorChartMeters - float2(batchUniforms.observerChartEastMeters, batchUniforms.observerChartSouthMeters);
    const float observerAltitudeMeters = max(batchUniforms.observerAltitudeMeters, 0.0);
    const float observerDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + observerAltitudeMeters * observerAltitudeMeters);
    const float fadeStartMeters = temperatureSeedAndFadeParameters.z;
    const float fadeEndMeters = max(temperatureSeedAndFadeParameters.w, fadeStartMeters + 1.0);
    const float distanceFadeFactor = 1.0 - smoothstep(fadeStartMeters, fadeEndMeters, observerDistanceMeters);
    const float effectiveScaleMeters = baseScaleMeters * distanceFadeFactor;
    if (effectiveScaleMeters <= 1.0e-5) {
        ArchetypeInstanceVertexOutput culledOutput = (ArchetypeInstanceVertexOutput)0;
        culledOutput.clipPosition = float4(2.0, 2.0, 2.0, 1.0);
        return culledOutput;
    }

    // Match deterministic molten-crust convective vertical heave in CdlodTerrain.vert.slang on category 1U blocks.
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

    // Cancellation-free planetary chart curvature projection matching VolumetricTerrainCommon.slang bit-for-bit.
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

    // Deterministic per-instance anisotropic aspect variation (+/-12%) so neighboring instances never look cloned.
    const float3 anisotropicFactor = float3(
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x1A2B3C4Du),
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x2B3C4D5Eu),
        0.88 + 0.24 * evaluateInstanceHashUnitFloat(deterministicSeed, 0x3C4D5E6Fu));
    const float3 scaledLocalPositionMeters = localPositionAndHeightFraction.xyz * (anisotropicFactor * effectiveScaleMeters);

    // Gentle wind sway on category 6U ground vegetation tufts driven by live elapsedSeconds, weighted by tip height^2.
    float3 windDisplacementMeters = float3(0.0, 0.0, 0.0);
    const float vertexHeightFraction = saturate(localPositionAndHeightFraction.w);
    if (categoryCode == 6u && effectiveScaleMeters > 1.0e-4) {
        const float seedPhase = evaluateInstanceHashUnitFloat(deterministicSeed, 0x71D4E29Au) * 6.2831853;
        const float gustPhase = dot(anchorChartMeters, float2(0.24, 0.17)) + seedPhase + liveElapsedSeconds * 1.65;
        const float flutterPhase = dot(anchorChartMeters, float2(-0.51, 0.43)) + seedPhase * 1.7 + liveElapsedSeconds * 3.35;
        const float heightWeight = vertexHeightFraction * vertexHeightFraction;
        const float swayEast = (0.11 * sin(gustPhase) + 0.035 * sin(flutterPhase)) * effectiveScaleMeters * heightWeight;
        const float swaySouth = (0.08 * cos(gustPhase * 0.85) + 0.030 * cos(flutterPhase)) * effectiveScaleMeters * heightWeight;
        const float bendDrop = -0.35 * (swayEast * swayEast + swaySouth * swaySouth) / max(effectiveScaleMeters, 0.1);
        windDisplacementMeters =
            chartEastTangent * swayEast + chartSouthTangent * swaySouth + curvedSurfaceUp * bendDrop;
    }

    const float3 curvedVertexOffsetMeters =
        scaledLocalPositionMeters.x * instanceRight +
        scaledLocalPositionMeters.y * curvedSurfaceUp +
        scaledLocalPositionMeters.z * instanceForward +
        windDisplacementMeters;
    const float3 eyeRelativeVertexMeters = anchorEyeRelativeMeters + curvedVertexOffsetMeters;

    const float3 inverseAnisotropicNormal = localNormalAndOcclusion.xyz / anisotropicFactor;
    const float3 curvedVertexNormal = normalize(
        inverseAnisotropicNormal.x * instanceRight +
        inverseAnisotropicNormal.y * curvedSurfaceUp +
        inverseAnisotropicNormal.z * instanceForward);

    ArchetypeInstanceVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativeVertexMeters, 1.0));
    output.worldCurvedNormal = curvedVertexNormal;
    output.localObjectPositionMeters = scaledLocalPositionMeters;
    output.surfaceOffsetFromEyeMeters = eyeRelativeVertexMeters;
    output.linearAlbedoAndRoughness = linearAlbedoAndRoughness;
    output.thermalHeightAndOcclusion = float4(
        temperatureSeedAndFadeParameters.x,
        vertexHeightFraction,
        saturate(localNormalAndOcclusion.w),
        anchorElevationMeters);
    output.chartPositionMeters = anchorChartMeters;
    output.categoryCode = categoryCode;
    output.deterministicSeed = deterministicSeed;
    return output;
}
