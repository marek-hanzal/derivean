// Indirect single-draw depth clear vertex shader for Virtual Shadow Maps: emits one 2-triangle quad per dirty
// physical 128x128 tile at clip depth z = 1.0 so ONLY dirty tiles are cleared while all cached tiles remain intact!
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer dirtyPageWorkList : register(t0, space0);
#else
[[vk::binding(0, 0)]] StructuredBuffer<VirtualShadowDirtyPageJob> dirtyPageWorkList;
#endif

struct ClearVirtualShadowPageVertexOutput {
    float4 clipPosition : SV_Position;
};

VirtualShadowDirtyPageJob loadClearDirtyPageJob(uint jobIndex) {
#ifdef DERIVEAN_DXIL
    return dirtyPageWorkList.Load<VirtualShadowDirtyPageJob>(jobIndex * 48u);
#else
    return dirtyPageWorkList[jobIndex];
#endif
}

[shader("vertex")]
ClearVirtualShadowPageVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                              uint instanceIdentifier : SV_InstanceID) {
    static const float2 unitQuadCorners[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(0.0, 1.0),
        float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0),
    };
    const VirtualShadowDirtyPageJob job = loadClearDirtyPageJob(instanceIdentifier);
    const float2 corner = unitQuadCorners[vertexIdentifier % 6u];
    const float inverseAtlasSidePages = 1.0 / float(virtualShadowPhysicalAtlasSidePages);
    const float atlasNormalizedX = (float(job.physicalTileAndVirtualSlot.x) + corner.x) * inverseAtlasSidePages;
    const float atlasNormalizedY = (float(job.physicalTileAndVirtualSlot.y) + corner.y) * inverseAtlasSidePages;

    ClearVirtualShadowPageVertexOutput output;
    output.clipPosition = float4(atlasNormalizedX * 2.0 - 1.0, 1.0 - atlasNormalizedY * 2.0, 1.0, 1.0);
    return output;
}
