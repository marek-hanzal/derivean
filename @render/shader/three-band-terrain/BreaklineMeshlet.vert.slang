#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"
#include "planet-surface/VolumetricTerrainCommon.slang"
#include "three-band-terrain/BreaklineMeshletCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<BreaklineMeshletBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer meshletVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<BreaklineMeshletBatchUniforms> batchUniforms;
StructuredBuffer<float4> meshletVertices;
#endif

float4 loadBreaklineMeshletVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return meshletVertices.Load<float4>(wordIndex * 16u);
#else
    return meshletVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for Band B (3..65.5 km) Garland & Heckbert QEM breakline-aligned adaptive meshlets.
[shader("vertex")]
BreaklineMeshletVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 2u * vertexIndex;
    const float4 positionAndSteepShellWeight = loadBreaklineMeshletVertexWord(wordBase);
    const float4 octahedralNormalAndThermalAlbedo = loadBreaklineMeshletVertexWord(wordBase + 1u);

    const float2 chartMeters = positionAndSteepShellWeight.xz;
    const float elevationMeters = positionAndSteepShellWeight.y;
    const float steepShellWeight = saturate(positionAndSteepShellWeight.w);
    const float3 chartUnitNormal = decodeOctahedralChartUnitNormal(octahedralNormalAndThermalAlbedo.xy);
    const float packedTemperatureWord = octahedralNormalAndThermalAlbedo.z;
    const float packedAlbedoWord = octahedralNormalAndThermalAlbedo.w;
    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float authoritativeMoltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedTemperatureWord);
    const float3 linearAlbedo = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float4 opticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const GnomonicCurvedSurfaceProjection projection =
        evaluateGnomonicCurvedSurfaceProjection(chartMeters, elevationMeters, uniforms.eyeMetersAndRadius);
    const float3 curvedNormalUnit = normalize(
        chartUnitNormal.x * projection.eastTangentUnit + chartUnitNormal.y * projection.outwardUnit +
        chartUnitNormal.z * projection.southTangentUnit);

    BreaklineMeshletVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = projection.eyeRelativePointMeters;
    output.planetCenteredPosition = projection.projectedPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.linearAlbedoAndSteepShellWeight = float4(linearAlbedo, steepShellWeight);
    output.opticalChannelsAndTemperature =
        float4(opticalChannels.x, opticalChannels.y, opticalChannels.w, surfaceTemperatureKelvin);
    output.chartUnitNormal = chartUnitNormal;
    output.tangentEastUnit = projection.eastTangentUnit;
    output.tangentSouthUnit = projection.southTangentUnit;
    output.shellBlockIndex = batchUniforms.shellBlockIndex;
    output.moltenPlateFlag = authoritativeMoltenPlateFlag;
    return output;
}
