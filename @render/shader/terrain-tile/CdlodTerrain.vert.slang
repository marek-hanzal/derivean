#include "planet-surface/VolumetricTerrainCommon.slang"

struct CdlodTerrainBatchUniforms {
    uint baseVertexOffset;
    float morphStartDistanceMeters;
    float morphEndDistanceMeters;
    float observerAltitudeMeters;
    float2 observerChartMeters;
    float reservedZero;
    float reservedOne;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<CdlodTerrainBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer cdlodVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<CdlodTerrainBatchUniforms> batchUniforms;
StructuredBuffer<float4> cdlodVertices;
#endif

float4 loadCdlodVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return cdlodVertices.Load<float4>(wordIndex * 16u);
#else
    return cdlodVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for unified 64x64 (65x65 vertex) CDLOD geomorphing terrain tiles (Strugar 2009).
// Morphs elevation and normal continuously between fine LOD L and coarse LOD L+1 using observer-fixed 3D chart
// distance (identical across shadow cascades, camera depth prepass, and Pass-1 opaque shading).
[shader("vertex")]
VolumetricTerrainVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndCoarseElevation = loadCdlodVertexWord(wordBase);
    const float4 fineAndCoarseOctahedralNormals = loadCdlodVertexWord(wordBase + 1u);
    const float4 packedMatterThermalAndAlbedo = loadCdlodVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndCoarseElevation.xz;
    const float2 horizontalDeltaMeters = chartMeters - batchUniforms.observerChartMeters;
    const float altitudeMeters = max(batchUniforms.observerAltitudeMeters, 0.0);
    const float morphDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + altitudeMeters * altitudeMeters);
    const float morphSpanMeters = max(batchUniforms.morphEndDistanceMeters - batchUniforms.morphStartDistanceMeters, 1.0);
    const float morphWeight = saturate((morphDistanceMeters - batchUniforms.morphStartDistanceMeters) / morphSpanMeters);

    float elevationMeters = lerp(positionAndCoarseElevation.y, positionAndCoarseElevation.w, morphWeight);
    const float3 fineUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.xy);
    const float3 coarseUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.zw);
    float3 unitNormalChart = normalize(lerp(fineUnitNormalChart, coarseUnitNormalChart, morphWeight));

    // Deterministic convective vertical heave and rocking on molten silicate crust tiles, evaluated identically in
    // shadow cascades, reversed-Z camera depth prepass, and Pass-1 COMPAREOP_EQUAL shading (zero Early-Z acne).
    const float liveElapsedSeconds = max(uniforms.solarIrradianceAndLightingOptions.y, 0.0);
    const float moltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedMatterThermalAndAlbedo.y);
    if (moltenPlateFlag > 0.5 && liveElapsedSeconds > 0.0) {
        const float heaveDistanceFade = 1.0 - smoothstep(260.0, 1400.0, morphDistanceMeters);
        if (heaveDistanceFade > 1.0e-3) {
            const float2 phaseOriginMeters =
                chartMeters + float2(uniforms.surfaceGrid.xy) / max(float(uniforms.surfaceGrid.z), 1.0);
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
            elevationMeters += heaveMeters;
            unitNormalChart = normalize(unitNormalChart + float3(-slopeEast, 0.0, -slopeSouth));
        }
    }

    return buildVolumetricTerrainVertexOutput(
        uniforms, chartMeters, elevationMeters, unitNormalChart, asuint(packedMatterThermalAndAlbedo.x),
        packedMatterThermalAndAlbedo.y, packedMatterThermalAndAlbedo.z, packedMatterThermalAndAlbedo.w, 0.0);
}
