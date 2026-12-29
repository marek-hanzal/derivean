#include "planet-surface/VolumetricTerrainCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VolumetricTerrainBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer volumetricVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VolumetricTerrainBatchUniforms> batchUniforms;
StructuredBuffer<float4> volumetricVertices;
#endif

float4 loadVolumetricDepthVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return volumetricVertices.Load<float4>(wordIndex * 16u);
#else
    return volumetricVertices[wordIndex];
#endif
}

// Dedicated minimal depth-only vertex shader for 3D Dual Contouring volumetric bricks across shadow cascades & prepass.
// Outputs strictly SV_Position (16 B vs 176 B) while matching VolumetricTerrain.vert bit-for-bit via shared helpers.
[shader("vertex")]
TerrainDepthOnlyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndPackedMaterial = loadVolumetricDepthVertexWord(wordBase);

    const float2 chartMeters = positionAndPackedMaterial.xz;
    float elevationMeters = positionAndPackedMaterial.y;
    if (uniforms.solarIrradianceAndLightingOptions.y > 0.0) {
        const float4 octahedralNormalAndThermalAlbedo = loadVolumetricDepthVertexWord(wordBase + 1u);
        const float2 observerChartMeters =
            float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
        const float observerAltitudeMeters = max(uniforms.chartUpWorldAndReserved.w, 0.0);
        const float2 horizontalDeltaMeters = chartMeters - observerChartMeters;
        const float observerDistanceMeters =
            sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + observerAltitudeMeters * observerAltitudeMeters);
        float unusedSlopeEast;
        float unusedSlopeSouth;
        elevationMeters += evaluateMoltenCrustVerticalHeaveMeters(
            uniforms, chartMeters, observerDistanceMeters, octahedralNormalAndThermalAlbedo.z, unusedSlopeEast,
            unusedSlopeSouth);
    }

    return buildTerrainDepthOnlyVertexOutput(uniforms, chartMeters, elevationMeters);
}
