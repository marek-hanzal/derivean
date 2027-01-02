// Resets SDL_GPUIndexedIndirectDrawCommand slots and occluded candidate counter directly on GPU (zero CPU upload).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> indirectDrawCommands : register(u0, space1);
RWStructuredBuffer<uint> cullCounters : register(u1, space1);
ConstantBuffer<ResetGpuIndirectUniforms> resetUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<ResetGpuIndirectUniforms> resetUniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> indirectDrawCommands;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> cullCounters;
#endif

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint slotIndex = threadIdentifier.x;
    if (slotIndex < resetUniforms.countsAndIndices.x) {
        // SDL_GPUIndexedIndirectDrawCommand layout: {num_indices, num_instances, first_index, vertex_offset, first_instance}.
        const uint baseWord = slotIndex * 5u;
        indirectDrawCommands[baseWord + 0u] = resetUniforms.countsAndIndices.y;
        indirectDrawCommands[baseWord + 1u] = 0u;
        indirectDrawCommands[baseWord + 2u] = 0u;
        indirectDrawCommands[baseWord + 3u] = 0u;
        indirectDrawCommands[baseWord + 4u] = 0u;
    }
    if (slotIndex < 4u && resetUniforms.countsAndIndices.z != 0u) {
        cullCounters[slotIndex] = 0u;
    }
}
