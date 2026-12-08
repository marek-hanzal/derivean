#include "world/SurfaceRenderQuadCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<SurfaceRenderQuad> visibleQuads : register(t0, space0);
#else
ConstantBuffer<SurfaceVertexUniforms> uniforms;
StructuredBuffer<SurfaceRenderQuad> visibleQuads;
#endif

[shader("vertex")]
float4 vsMain(uint vertexIdentifier : SV_VertexID) : SV_Position {
    const uint quadIndex = vertexIdentifier / 6u;
    if (quadIndex >= uniforms.maximumQuadCapacity) {
        return float4(2.0, 2.0, 2.0, 1.0);
    }
    const SurfaceRenderQuad quad = visibleQuads[quadIndex];
    const float3 position = surfaceQuadVertexPosition(
        quad, surfaceQuadFaceSlot(quad), surfaceQuadCornerIndex(vertexIdentifier)
    );
    return mul(uniforms.viewProjectionMatrix, float4(position, 1.0));
}
