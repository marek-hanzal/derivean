#include "hdr-bloom/HdrBloomCommon.slang"

[shader("vertex")]
HdrBloomVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 clipCorners[3] = {
        float2(-1.0, -1.0),
        float2(3.0, -1.0),
        float2(-1.0, 3.0),
    };
    const float2 point = clipCorners[vertexIdentifier];
    HdrBloomVertexOutput output;
    output.clipPosition = float4(point, 0.0, 1.0);
    output.textureCoordinate = float2(0.5 * point.x + 0.5, 0.5 - 0.5 * point.y);
    return output;
}
