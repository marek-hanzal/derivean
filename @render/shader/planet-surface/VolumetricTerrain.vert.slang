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

float4 loadVolumetricVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return volumetricVertices.Load<float4>(wordIndex * 16u);
#else
    return volumetricVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for compact 48-byte (3 x float4) 3D Dual Contouring volumetric terrain bricks.
// Evaluates identical molten-crust convective heave as CdlodTerrain.vert so Band A <-> Band B borders stay watertight.
[shader("vertex")]
VolumetricTerrainVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndPackedMaterial = loadVolumetricVertexWord(wordBase);
    const float4 octahedralNormalAndThermalAlbedo = loadVolumetricVertexWord(wordBase + 1u);
    const float4 stratigraphicAndFractureAttributes = loadVolumetricVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndPackedMaterial.xz;
    float elevationMeters = positionAndPackedMaterial.y;
    float3 unitNormalChart = decodeOctahedralChartUnitNormal(octahedralNormalAndThermalAlbedo.xy);
    if (uniforms.solarIrradianceAndLightingOptions.y > 0.0) {
        const float2 observerChartMeters =
            float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
        const float observerAltitudeMeters = max(uniforms.chartUpWorldAndReserved.w, 0.0);
        const float2 horizontalDeltaMeters = chartMeters - observerChartMeters;
        const float observerDistanceMeters =
            sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + observerAltitudeMeters * observerAltitudeMeters);
        applyMoltenCrustVerticalHeave(uniforms, chartMeters, observerDistanceMeters,
                                      octahedralNormalAndThermalAlbedo.z, elevationMeters, unitNormalChart);
    }

    return buildVolumetricTerrainVertexOutput(
        uniforms, chartMeters, elevationMeters, unitNormalChart, asuint(positionAndPackedMaterial.w),
        octahedralNormalAndThermalAlbedo.z, octahedralNormalAndThermalAlbedo.w,
        stratigraphicAndFractureAttributes.x, stratigraphicAndFractureAttributes.y);
}
