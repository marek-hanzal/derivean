// Resets the 6 indirect draw command slots for SIMD-classified Deferred Visibility Buffer tile bins directly on GPU.
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> indirectDrawCommands : register(u0, space1);
#else
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> indirectDrawCommands;
#endif

[numthreads(8, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint binIndex = threadIdentifier.x;
    if (binIndex < deferredTileBinCount) {
        // SDL_GPUIndirectDrawCommand layout: {num_vertices, num_instances, first_vertex, first_instance}.
        const uint baseWord = binIndex * 4u;
        indirectDrawCommands[baseWord + 0u] = 6u;
        indirectDrawCommands[baseWord + 1u] = 0u;
        indirectDrawCommands[baseWord + 2u] = 0u;
        indirectDrawCommands[baseWord + 3u] = 0u;
    }
}
