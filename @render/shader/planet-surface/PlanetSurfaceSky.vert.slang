#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space1);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("vertex")]
PlanetSurfaceSkyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 coordinates[3] = {float2(-1, -1), float2(3, -1), float2(-1, 3)};
    const float2 point = coordinates[vertexIdentifier];
    PlanetSurfaceSkyVertexOutput output;
    output.clipPosition = float4(point, 0.0, 1.0);
    output.worldRay = uniforms.worldLookAndExposure.xyz + uniforms.worldRight.xyz * point.x + uniforms.worldUp.xyz * point.y;
    return output;
}
