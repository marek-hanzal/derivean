#include "voxel-render/FlightProjection.slang"
#include "voxel-render/FlightSurfaceVaryings.slang"

struct FlightTriangle {
    [[vk::location(0)]] float3 first : TEXCOORD0;
    [[vk::location(1)]] float3 second : TEXCOORD1;
    [[vk::location(2)]] float3 third : TEXCOORD2;
    [[vk::location(3)]] float3 outward : TEXCOORD3;
    [[vk::location(4)]] float4 reflectanceAndRoughness : TEXCOORD4;
    [[vk::location(5)]] float4 emissionAndGloss : TEXCOORD5;
    [[vk::location(6)]] uint sourcePoint : TEXCOORD6;
};

[shader("vertex")]
FlightSurfaceVaryings vertexMain(FlightTriangle triangle, uint corner : SV_VertexID) {
    FlightSurfaceVaryings output;
    const float3 offset = corner == 0 ? triangle.first : corner == 1 ? triangle.second : triangle.third;
    output.fromEye = projection.originFromEyeAndEdge.xyz + offset;
    output.clipPosition = flightClip(output.fromEye);
    output.outward = triangle.outward;
    output.reflectanceAndRoughness = triangle.reflectanceAndRoughness;
    output.emissionAndGloss = triangle.emissionAndGloss;
    output.sourcePoint = triangle.sourcePoint;
    return output;
}
