// Cohesive RenderGraph async-compute overlap compiler contract test suite (255 lines): exercises wave-disjoint
// aliasing, synthetic RAW/WAR/WAW/cycle rejection, Retina planet topology, and 64x64 tiny-extent Wave-4 safety.
#pragma once

#include "planet-surface/fn/BuildPlanetSurfaceRenderGraph.hpp"
#include "render-graph/fn/CompileRenderGraphAsyncSchedule.hpp"
#include "render-graph/fn/CompileRenderGraphTransientAliasing.hpp"
#include "render-graph/fn/ValidateRenderGraphAsyncSchedule.hpp"
#include "render-graph/fn/ValidateRenderGraphCompilation.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyAsyncComputeOverlapCompilerContracts() {
    using namespace derivean::render::renderGraph;
    using namespace derivean::render::world;

    constexpr SDL_GPUTextureUsageFlags sampledComputeUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags colorSampledUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUBufferUsageFlags computeReadWriteUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    // 1. Disjoint pass indices landing in the SAME concurrent wave MUST NOT alias the same physical slot, whereas
    //    serial mode safely aliases them onto one physical slot.
    RenderGraphDefinition waveAliasingGraph{};
    waveAliasingGraph.enableAliasing = true;
    waveAliasingGraph.enableAsyncComputeOverlap = true;
    waveAliasingGraph.enableAuxiliaryAsyncCommandBuffer = true;
    waveAliasingGraph.textures = {
        {0U, "GraphicsScratchTexture", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, colorSampledUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
        {1U, "AsyncComputeScratchTexture", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, sampledComputeUsage, 640U, 360U,
         1U, SDL_GPU_SAMPLECOUNT_1, false, true},
        {2U, "FinalDisplayTexture", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, colorSampledUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
    };
    waveAliasingGraph.buffers = {
        {0U, "AsyncFroxelBuffer", computeReadWriteUsage, 65536U, false},
        {1U, "AsyncOcclusionBuffer", computeReadWriteUsage, 65536U, false},
    };
    waveAliasingGraph.passes = {
        {
            .passIndex = 0U,
            .passName = "GraphicsBasePass",
            .writeTextureIdentifiers = {0U},
            .queueClass = RenderGraphQueueClass::Graphics,
        },
        {
            .passIndex = 1U,
            .passName = "AsyncFroxelPass",
            .writeTextureIdentifiers = {1U},
            .writeBufferIdentifiers = {0U},
            .queueClass = RenderGraphQueueClass::AsyncCompute,
            .allowComputeEncoderBatchMerge = true,
            .eligibleForAuxiliaryAsyncCommandBuffer = true,
        },
        {
            .passIndex = 2U,
            .passName = "AsyncOcclusionPass",
            .writeBufferIdentifiers = {1U},
            .queueClass = RenderGraphQueueClass::AsyncCompute,
            .allowComputeEncoderBatchMerge = true,
        },
        {
            .passIndex = 3U,
            .passName = "GraphicsCompositePass",
            .writeTextureIdentifiers = {2U},
            .readBufferIdentifiers = {0U, 1U},
            .queueClass = RenderGraphQueueClass::Graphics,
        },
    };

    const RenderGraphCompilationResult overlappedCompilation = compileRenderGraphTransientAliasing(waveAliasingGraph);
    RenderGraphDefinition serialAliasingGraph = waveAliasingGraph;
    serialAliasingGraph.enableAsyncComputeOverlap = false;
    serialAliasingGraph.enableAuxiliaryAsyncCommandBuffer = false;
    const RenderGraphCompilationResult serialCompilation = compileRenderGraphTransientAliasing(serialAliasingGraph);

    // Texture 0 lives solely in Pass 0 (Wave 0) and Texture 1 lives solely in Pass 1 (Wave 0):
    //   - Overlapped mode MUST keep Texture 0 and Texture 1 in DISTINCT physical slots (wave-disjointness!).
    //   - Serial mode puts Pass 0 in Wave 0 and Pass 1 in Wave 1 -> safely shares 1 slot for Textures 0, 1, and 2!
    const bool waveAliasingSafe = overlappedCompilation.valid && overlappedCompilation.overlapViolationCount == 0U &&
                                  overlappedCompilation.waveAliasingViolationCount == 0U &&
                                  overlappedCompilation.asyncSchedule.overlappedWaveCount == 1U &&
                                  overlappedCompilation.asyncSchedule.asyncComputeOverlappedPassCount == 2U &&
                                  overlappedCompilation.asyncSchedule.eliminatedComputeBarrierCount == 1U &&
                                  overlappedCompilation.asyncSchedule.crossQueueSyncPointCount == 1U &&
                                  overlappedCompilation.asyncSchedule.asyncComputeCommandBufferCount == 1U &&
                                  overlappedCompilation.textureBindings[0U].physicalSlotIndex !=
                                      overlappedCompilation.textureBindings[1U].physicalSlotIndex &&
                                  overlappedCompilation.bufferBindings[0U].physicalSlotIndex !=
                                      overlappedCompilation.bufferBindings[1U].physicalSlotIndex &&
                                  serialCompilation.valid && serialCompilation.physicalTextureSlots.size() == 1U;

    // 2. Validator MUST reject synthetic wave-aliasing corruption even when pass indices are disjoint.
    RenderGraphCompilationResult corruptedAliasing = overlappedCompilation;
    corruptedAliasing.physicalTextureSlots[0U].occupiedLifetimes.push_back(TransientResourceLifetime{1U, 1U, 0U, 0U});
    const bool waveCorruptionRejected = !validateRenderGraphCompilation(waveAliasingGraph, corruptedAliasing) &&
                                        corruptedAliasing.waveAliasingViolationCount >= 1U && !corruptedAliasing.valid;

    // 3. Synthetic ReadAfterWrite, WriteAfterRead, and WriteAfterWrite hazard detection + rejection.
    RenderGraphDefinition hazardGraph{};
    hazardGraph.enableAliasing = true;
    hazardGraph.enableAsyncComputeOverlap = true;
    hazardGraph.buffers = {{0U, "SharedHazardBuffer", computeReadWriteUsage, 4096U, false}};
    hazardGraph.passes = {
        {.passIndex = 0U,
         .passName = "ProducerWrite",
         .writeBufferIdentifiers = {0U},
         .queueClass = RenderGraphQueueClass::AsyncCompute},
        {.passIndex = 1U,
         .passName = "ConsumerRead",
         .readBufferIdentifiers = {0U},
         .queueClass = RenderGraphQueueClass::Graphics},
        {.passIndex = 2U,
         .passName = "OverwriteAfterRead",
         .writeBufferIdentifiers = {0U},
         .queueClass = RenderGraphQueueClass::AsyncCompute},
        {.passIndex = 3U,
         .passName = "OverwriteAfterWrite",
         .writeBufferIdentifiers = {0U},
         .queueClass = RenderGraphQueueClass::AsyncCompute},
    };
    const RenderGraphAsyncSchedule hazardSchedule = compileRenderGraphAsyncSchedule(hazardGraph);
    const auto hasHazardKind = [&](RenderGraphHazardKind expectedKind) noexcept {
        return std::ranges::any_of(hazardSchedule.dependencyEdges, [&](const RenderGraphDependencyEdge& edge) noexcept {
            return edge.hazardKind == expectedKind;
        });
    };
    const bool allHazardKindsDerived = hazardSchedule.valid && hazardSchedule.unresolvedHazardCount == 0U &&
                                       hasHazardKind(RenderGraphHazardKind::ReadAfterWrite) &&
                                       hasHazardKind(RenderGraphHazardKind::WriteAfterRead) &&
                                       hasHazardKind(RenderGraphHazardKind::WriteAfterWrite);

    const auto rejectsViolatedEdge = [&](std::uint32_t consumerPassIndex, std::uint32_t forcedWaveIndex) {
        RenderGraphAsyncSchedule brokenSchedule = hazardSchedule;
        for (RenderGraphScheduledPass& scheduledPass : brokenSchedule.scheduledPasses) {
            if (scheduledPass.passIndex == consumerPassIndex) {
                scheduledPass.executionWaveIndex = forcedWaveIndex;
            }
        }
        return !validateRenderGraphAsyncSchedule(hazardGraph, brokenSchedule) &&
               brokenSchedule.unresolvedHazardCount >= 1U;
    };
    const bool rawWarWawRejected =
        rejectsViolatedEdge(1U, 0U) && rejectsViolatedEdge(2U, 1U) && rejectsViolatedEdge(3U, 2U);

    // 4. Cyclic explicit dependency graph MUST be rejected cleanly.
    RenderGraphDefinition cyclicGraph = hazardGraph;
    cyclicGraph.passes[0U].explicitDependencyPassIndices = {3U};
    const RenderGraphAsyncSchedule cyclicSchedule = compileRenderGraphAsyncSchedule(cyclicGraph);
    const bool cycleRejected = !cyclicSchedule.valid && cyclicSchedule.hasCycle;

    // 5. Live Planet Surface RenderGraph topology audit (1280x720 + 2880x1800, single + auxiliary command buffer).
    const PlanetSurfaceRenderGraphTopologyInputs retinaTopology{
        .backingWidthPixels = 2880U,
        .backingHeightPixels = 1800U,
        .skyLayerWidthPixels = 960U,
        .skyLayerHeightPixels = 540U,
        .hasAtmosphere = true,
        .useLinearHdrPipeline = true,
        .useTemporalSuperResolution = true,
        .hdrSceneSupportsComputeStorageWrite = true,
        .hasResolvedSurfaceBuffer = true,
        .enableAliasing = true,
        .enableAsyncComputeOverlap = true,
        .enableAuxiliaryAsyncCommandBuffer = true,
    };
    const RenderGraphDefinition planetGraph = buildPlanetSurfaceRenderGraphDefinition(retinaTopology);
    const RenderGraphCompilationResult planetCompilation = compileRenderGraphTransientAliasing(planetGraph);
    const bool planetScheduleValid = planetCompilation.valid && !planetCompilation.asyncSchedule.hasCycle &&
                                     planetCompilation.asyncSchedule.unresolvedHazardCount == 0U &&
                                     planetCompilation.overlapViolationCount == 0U &&
                                     planetCompilation.waveAliasingViolationCount == 0U &&
                                     planetCompilation.asyncSchedule.overlappedWaveCount >= 3U &&
                                     planetCompilation.asyncSchedule.asyncComputeOverlappedPassCount >= 8U &&
                                     planetCompilation.asyncSchedule.eliminatedComputeBarrierCount >= 5U &&
                                     planetCompilation.asyncSchedule.crossQueueSyncPointCount >= 4U &&
                                     planetCompilation.asyncSchedule.asyncComputeCommandBufferCount == 1U &&
                                     planetCompilation.transientReductionPercent >= 50.0;

    // 6. Tiny-extent (64x64) wave-disjointness regression check: ResetDeferredTileClassification runs in Wave 4
    //    alongside ContactShadows, so DeferredTileIndirectDraw MUST NOT alias any Wave-4 transient buffer, and
    //    SkyAtmosphereLayer MUST be marked scheduledInAuxiliaryCommandBuffer when auxiliary Wave-0 CB is enabled.
    PlanetSurfaceRenderGraphTopologyInputs tinyTopology = retinaTopology;
    tinyTopology.backingWidthPixels = 64U;
    tinyTopology.backingHeightPixels = 64U;
    tinyTopology.skyLayerWidthPixels = 32U;
    tinyTopology.skyLayerHeightPixels = 32U;
    const RenderGraphDefinition tinyGraph = buildPlanetSurfaceRenderGraphDefinition(tinyTopology);
    const RenderGraphCompilationResult tinyCompilation = compileRenderGraphTransientAliasing(tinyGraph);
    const auto findBufferBinding =
        [&](PlanetSurfaceTransientBufferIdentifier identifier) noexcept -> const CompiledTransientBufferBinding* {
        const std::uint32_t targetIdentifier = toTransientResourceIdentifier(identifier);
        for (const CompiledTransientBufferBinding& binding : tinyCompilation.bufferBindings) {
            if (binding.resourceIdentifier == targetIdentifier) {
                return &binding;
            }
        }
        return nullptr;
    };
    const auto* indirectDrawBinding =
        findBufferBinding(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw);
    const auto* shadowDirtyBinding =
        findBufferBinding(PlanetSurfaceTransientBufferIdentifier::VirtualShadowDirtyPageWorkList);
    const auto* shadowPairsBinding =
        findBufferBinding(PlanetSurfaceTransientBufferIdentifier::VirtualShadowPatchPageDrawPairs);
    const auto* virtualTerrainDirtyBinding =
        findBufferBinding(PlanetSurfaceTransientBufferIdentifier::VirtualTerrainDirtyPageWorkList);
    std::uint32_t contactShadowsWave = invalidRenderGraphPassIndex;
    std::uint32_t resetTileWave = invalidRenderGraphPassIndex;
    bool skyMarkedAuxiliary = false;
    for (const RenderGraphScheduledPass& scheduledPass : tinyCompilation.asyncSchedule.scheduledPasses) {
        if (scheduledPass.passName == "ContactShadows") {
            contactShadowsWave = scheduledPass.executionWaveIndex;
        } else if (scheduledPass.passName == "ResetDeferredTileClassification") {
            resetTileWave = scheduledPass.executionWaveIndex;
        } else if (scheduledPass.passName == "SkyAtmosphereLayer") {
            skyMarkedAuxiliary = scheduledPass.scheduledInAuxiliaryCommandBuffer;
        }
    }
    const bool tinyExtentWaveFourSafe =
        tinyCompilation.valid && tinyCompilation.overlapViolationCount == 0U &&
        tinyCompilation.waveAliasingViolationCount == 0U && indirectDrawBinding != nullptr &&
        shadowDirtyBinding != nullptr && shadowPairsBinding != nullptr && virtualTerrainDirtyBinding != nullptr &&
        contactShadowsWave != invalidRenderGraphPassIndex && resetTileWave == contactShadowsWave &&
        indirectDrawBinding->lifetime.firstWaveIndex <= contactShadowsWave &&
        indirectDrawBinding->physicalSlotIndex != shadowDirtyBinding->physicalSlotIndex &&
        indirectDrawBinding->physicalSlotIndex != shadowPairsBinding->physicalSlotIndex &&
        indirectDrawBinding->physicalSlotIndex != virtualTerrainDirtyBinding->physicalSlotIndex && skyMarkedAuxiliary;

    const bool passed = waveAliasingSafe && waveCorruptionRejected && allHazardKindsDerived && rawWarWawRejected &&
                        cycleRejected && planetScheduleValid && tinyExtentWaveFourSafe;
    std::printf(
        "[async-compute-overlap] compiler: waveAliasing=%d waveGuard=%d hazards=%d hazardGuard=%d cycleGuard=%d "
        "tinyWave4=%d planetGraph(waves=%u overlappedWaves=%u overlappedPasses=%u eliminatedBarriers=%u syncPoints=%u "
        "auxBuffers=%u vramReduction=%.1f%%) -> %s\n",
        waveAliasingSafe ? 1 : 0, waveCorruptionRejected ? 1 : 0, allHazardKindsDerived ? 1 : 0,
        rawWarWawRejected ? 1 : 0, cycleRejected ? 1 : 0, tinyExtentWaveFourSafe ? 1 : 0,
        planetCompilation.asyncSchedule.executionWaveCount, planetCompilation.asyncSchedule.overlappedWaveCount,
        planetCompilation.asyncSchedule.asyncComputeOverlappedPassCount,
        planetCompilation.asyncSchedule.eliminatedComputeBarrierCount,
        planetCompilation.asyncSchedule.crossQueueSyncPointCount,
        planetCompilation.asyncSchedule.asyncComputeCommandBufferCount, planetCompilation.transientReductionPercent,
        passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
