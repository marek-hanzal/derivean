// Stage compute shader evaluating Band B stratigraphic shell raymarch queries in parallel on SDL_GPU hardware
// (Policarpo, Oliveira, and Comba 2005; docs/credits.md).
#include "stratigraphic-shell/StratigraphicShellRaymarch.slang"

#ifdef DERIVEAN_DXIL
StructuredBuffer<CompiledStratigraphicShellBlock> shellBlocks : register(t0, space0);
StructuredBuffer<StratigraphicShellRaymarchGpuQuery> raymarchQueries : register(t1, space0);
RWStructuredBuffer<StratigraphicShellRaymarchResult> raymarchResults : register(u0, space1);
ConstantBuffer<uint4> dispatchUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniform buffers first, then read-only storage buffers, then read-write storage buffers.
ConstantBuffer<uint4> dispatchUniforms;
StructuredBuffer<CompiledStratigraphicShellBlock> shellBlocks;
StructuredBuffer<StratigraphicShellRaymarchGpuQuery> raymarchQueries;
RWStructuredBuffer<StratigraphicShellRaymarchResult> raymarchResults;
#endif

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint queryIndex = threadIdentifier.x;
    if (queryIndex >= dispatchUniforms.x) {
        return;
    }
    const StratigraphicShellRaymarchGpuQuery query = raymarchQueries[queryIndex];
    const CompiledStratigraphicShellBlock block = shellBlocks[query.shellBlockIndex];
    raymarchResults[queryIndex] = evaluateStratigraphicShellRaymarch(
        block, query.entryPositionAndDistanceMeters.xyz, query.macroWallUnitNormalAndReserved.xyz,
        query.viewRayDirectionUnitAndReserved.xyz, query.lightDirectionUnitAndReserved.xyz,
        query.entryPositionAndDistanceMeters.w, query.linearStepCount, query.binaryRefinementStepCount,
        query.shadowStepCount);
}
