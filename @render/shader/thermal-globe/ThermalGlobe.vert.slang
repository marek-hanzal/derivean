#include "thermal-globe/ThermalGlobeExposure.slang"
#include "thermal-globe/ThermalGlobeUniforms.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space1);
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
#endif

[shader("vertex")]
ThermalGlobeVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 triangleCoordinates[3] = {float2(-1, -1), float2(3, -1), float2(-1, 3)};
    const float2 clipCoordinates = triangleCoordinates[vertexIdentifier];
    const float4 worldPoint = mul(uniforms.inverseViewProjection, float4(clipCoordinates, 1.0, 1.0));
    const float temperatureKelvin = uniforms.temperatureEmissivityAndMapCenter.x;
    const float emissivity = uniforms.temperatureEmissivityAndMapCenter.y;
    ThermalGlobeVertexOutput output;
    output.clipPosition = float4(clipCoordinates, 0.0, 1.0);
    output.worldRay = worldPoint.xyz / worldPoint.w - uniforms.cameraPositionAndRadius.xyz;
    output.clipCoordinates = clipCoordinates;
    output.previewEmissionRadiance = compressThermalGlobeHighlights(
        emissivity * computePhysicalBlackbodyLinearColor(temperatureKelvin));
    return output;
}
