// Resets per-frame GPU surfel indirect dispatch arguments, atomic counters, 16x16 screen-tile list counts, and
// the 32-bit visibilitySurfelWinnerBuffer to 0u before brick culling and 2-subpass surfel rasterization.
#include "gpu-surfels/GpuSurfelShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> indirectAndCountersBuffer : register(u0, space1);
RWStructuredBuffer<uint> tileSurfelCountsBuffer : register(u1, space1);
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer : register(u2, space1);
ConstantBuffer<GpuSurfelResetUniforms> resetUniforms : register(b0, space2);
#else
ConstantBuffer<GpuSurfelResetUniforms> resetUniforms;
RWStructuredBuffer<uint> indirectAndCountersBuffer;
RWStructuredBuffer<uint> tileSurfelCountsBuffer;
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer;
#endif

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint elementIndex = threadIdentifier.x;
    if (elementIndex < 16u) {
        uint initialValue = 0u;
        // Indirect dispatch command 0 (offset 0B): visibleBrickDispatch = {0, 1, 1}.
        // Indirect dispatch command 1 (offset 16B): smallSurfelDispatch = {0, 1, 1}.
        // Indirect dispatch command 2 (offset 48B): nonEmptyLargeTileDispatch = {0, 1, 1}.
        if (elementIndex == 1u || elementIndex == 2u || elementIndex == 5u || elementIndex == 6u ||
            elementIndex == 13u || elementIndex == 14u) {
            initialValue = 1u;
        }
        indirectAndCountersBuffer[elementIndex] = initialValue;
    }

    const uint tileCount = resetUniforms.resetCounts.x;
    if (elementIndex < tileCount) {
        tileSurfelCountsBuffer[elementIndex] = 0u;
    }

    const uint pixelCount = resetUniforms.resetCounts.y;
    if (elementIndex < pixelCount) {
        visibilitySurfelWinnerBuffer[elementIndex] = 0u;
    }
}
