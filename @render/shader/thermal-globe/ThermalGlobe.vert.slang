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
    const float3 cameraRight = uniforms.cameraRightAndAspect.xyz;
    const float viewportAspectRatio = uniforms.cameraRightAndAspect.w;
    const float3 cameraUp = uniforms.cameraUpAndTangentHalfFieldOfView.xyz;
    const float tangentHalfFieldOfView = uniforms.cameraUpAndTangentHalfFieldOfView.w;
    const float3 cameraForward = uniforms.cameraForwardAndAltitudeUnits.xyz;
    const float temperatureKelvin = uniforms.temperatureEmissivityAndMapCenter.x;
    const float emissivity = uniforms.temperatureEmissivityAndMapCenter.y;

    ThermalGlobeVertexOutput output;
    output.clipPosition = float4(clipCoordinates, 0.0, 1.0);
    // Direct orthonormal camera-basis ray avoids near-plane float32 precision loss during deep orbital zoom.
    output.worldRay = cameraForward +
        clipCoordinates.x * viewportAspectRatio * tangentHalfFieldOfView * cameraRight +
        clipCoordinates.y * tangentHalfFieldOfView * cameraUp;
    output.clipCoordinates = clipCoordinates;
    output.previewEmissionRadiance = emissivity * computePhysicalBlackbodyLinearColor(temperatureKelvin);
    return output;
}
