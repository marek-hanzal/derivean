#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Canonical fullscreen triangle vertex shader shared by opaque depth downsample, Dual-Kawase upsample,
// and the final filmic display composite pass.
[shader("vertex")]
FullscreenTriangleVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 clipCorners[3] = {
        float2(-1.0, -1.0),
        float2(3.0, -1.0),
        float2(-1.0, 3.0),
    };
    const float2 cornerPoint = clipCorners[vertexIdentifier];
    FullscreenTriangleVertexOutput output;
    output.clipPosition = float4(cornerPoint, 0.0, 1.0);
    output.textureCoordinate = float2(0.5 * cornerPoint.x + 0.5, 0.5 - 0.5 * cornerPoint.y);
    return output;
}
