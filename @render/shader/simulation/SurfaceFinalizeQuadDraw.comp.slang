#include "world/SurfaceQuadDrawCommand.slang"

struct SurfaceQuadDrawFinalizationUniforms {
    uint4 capacityAndPadding;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceQuadDrawFinalizationUniforms> uniforms : register(b0, space2);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u0, space1);
#else
ConstantBuffer<SurfaceQuadDrawFinalizationUniforms> uniforms;
RWStructuredBuffer<uint> indirectDrawCommandWords;
#endif

[shader("compute")]
[numthreads(1, 1, 1)]
void csMain() {
    const uint requestedQuadCount = indirectDrawCommandWords[requestedSurfaceQuadCountWord];
    const uint keptQuadCount = min(requestedQuadCount, uniforms.capacityAndPadding.x);

    // Every reservation writes its intersection with [0, maximumQuadCapacity).
    indirectDrawCommandWords[indirectDrawVertexCountWord] = keptQuadCount * verticesPerSurfaceQuad;
    indirectDrawCommandWords[droppedSurfaceQuadCountWord] = requestedQuadCount - keptQuadCount;
}
