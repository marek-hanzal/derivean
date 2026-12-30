// Batched sparse 3D toroidal indirection clipmap writer (ALWAYS bound with cycle = false on persistent texture).
#include "sparse-sdf/SparseSdfSharedTypes.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer indirectionUpdates : register(t0, space0);
WTexture3D<uint> sparseSdfIndirectionClipmap : register(u0, space1);
ConstantBuffer<uint4> dispatchHeader : register(b0, space2);
#else
ConstantBuffer<uint4> dispatchHeader;
StructuredBuffer<SparseSdfIndirectionUpdate> indirectionUpdates;
WTexture3D<uint> sparseSdfIndirectionClipmap;
#endif

SparseSdfIndirectionUpdate loadIndirectionUpdate(uint index) {
#ifdef DERIVEAN_DXIL
    return indirectionUpdates.Load<SparseSdfIndirectionUpdate>(index * 16u);
#else
    return indirectionUpdates[index];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= dispatchHeader.x) {
        return;
    }
    const SparseSdfIndirectionUpdate updateRecord = loadIndirectionUpdate(threadIdentifier.x);
    sparseSdfIndirectionClipmap.Store(updateRecord.texelCoordinateAndValue.xyz, updateRecord.texelCoordinateAndValue.w);
}
