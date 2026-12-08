// Cohesive POD container for GPU simulation compute pipelines, 3-slot rollback-protected storage buffers, transfer staging buffers, probe ring, and async readback state (257 lines).
#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "pipeline/type/CompiledProductionSimulationPlan.hpp"
#include "simulation/type/PlanetMantleDiffusionChebyshevCache.hpp"
#include "simulation/type/PlanetReadbackMetadata.hpp"
#include "simulation/type/ProbeHorizonSeamPatchCache.hpp"
#include "simulation/type/SimulationExecutionDispatchTrace.hpp"
#include "time/type/SimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>
#include <vector>

namespace derivean::render::simulation {

struct ProbeSlotDispatchMetadata {
    std::uint64_t anchorGeneration = 0ULL;
    glm::vec3 rayOriginMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 rayDirectionUnit{0.0f, 0.0f, -1.0f};
    float domain3RemainderEastMeters = 0.0f;
    float domain3RemainderNorthMeters = 0.0f;
};

struct PendingReplayTimingSubmission {
    SDL_GPUFence* submissionFence = nullptr;
    std::uint32_t physicsEventCount = 0U;
    std::uint64_t dispatchStartSteadyClockNanoseconds = 0ULL;
};

// Plain POD handle container for GPU Compute pipelines, VRAM storage buffers, transfer staging buffers,
// ping-pong indices, and async readback fences owned by GpuSimulationEngine.
struct GpuSimulationResources {
    SDL_GPUDevice* gpuDevice = nullptr;

    SDL_GPUComputePipeline* planetEdgeFluxPipeline = nullptr;
    SDL_GPUComputePipeline* planetCellUpdatePipeline = nullptr;
    SDL_GPUComputePipeline* planetRadiativeJumpPipeline = nullptr;
    SDL_GPUComputePipeline* planetMantleDiffusionInitializePipeline = nullptr;
    SDL_GPUComputePipeline* planetMantleDiffusionStepPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceFluidStepPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceFluidStepDualPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceInitializeDomainsPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceRadiativeJumpPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceAnchorInteriorStepPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceFluidCouplePipeline = nullptr;
    SDL_GPUComputePipeline* surfaceCouplingRefluxPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceFluidShiftPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceApplyModificationPipeline = nullptr;
    SDL_GPUComputePipeline* surfaceCompositePersistentSitePipeline = nullptr;
    SDL_GPUComputePipeline* surfaceLedgerAccumulatePipeline = nullptr;
    SDL_GPUComputePipeline* surfaceProbePipeline = nullptr;

    static constexpr std::uint32_t kPlanetBufferSlotCount = 3U;
    static constexpr std::uint32_t kSurfaceBufferSlotCount = 3U;
    static constexpr std::uint32_t kDomainBoundaryLedgerBufferSlotCount = 3U;
    static constexpr std::uint32_t kSurfaceAnchorInteriorBufferSlotCount = 3U;

    SDL_GPUBuffer* materialTableBuffer = nullptr;
    glm::uvec4 rigidSurfaceMaterialSlots{0U};
    SDL_GPUBuffer* planetEdgeBuffer = nullptr;
    SDL_GPUBuffer* planetTopologyBuffer = nullptr;
    SDL_GPUBuffer* planetGlobeVertexBuffer = nullptr;
    SDL_GPUBuffer* orbitalGlobeBoundsBuffer = nullptr;
    SDL_GPUBuffer* planetEdgeFluxBuffer = nullptr;
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetCellStateBuffers{nullptr, nullptr, nullptr};
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetMantleLayerBuffers{nullptr, nullptr, nullptr};
    SDL_GPUBuffer* planetMantleDiffusionStencilBuffer = nullptr;
    SDL_GPUBuffer* planetMantleDiffusionFirstTermBuffer = nullptr;
    std::array<SDL_GPUBuffer*, 3> planetMantleDiffusionTermBuffers{nullptr, nullptr, nullptr};
    SDL_GPUBuffer* planetMantleDiffusionAccumulationBuffer = nullptr;
    std::array<SDL_GPUBuffer*, kSurfaceBufferSlotCount> surfaceCellStateBuffers{nullptr, nullptr, nullptr};
    SDL_GPUBuffer* groupFluxScratchBuffer = nullptr;
    std::array<SDL_GPUBuffer*, kDomainBoundaryLedgerBufferSlotCount> domainBoundaryLedgerBuffers{
        nullptr, nullptr, nullptr
    };
    SDL_GPUBuffer* domainBoundaryLedgerScratchBuffer = nullptr;
    SDL_GPUBuffer* probeOutputBuffer = nullptr;
    SDL_GPUBuffer* surfacePlanetPatchBuffer = nullptr;
    SDL_GPUBuffer* probeHorizonSeamPatchBuffer = nullptr;
    std::array<SDL_GPUBuffer*, kSurfaceAnchorInteriorBufferSlotCount> surfaceAnchorInteriorBuffers{
        nullptr, nullptr, nullptr
    };

    static constexpr std::size_t kProbeRingSlotCount = 4U;
    static constexpr std::size_t kMaximumInFlightRetiredSubmissionFences = 16U;

    SDL_GPUTransferBuffer* planetUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* planetMantleLayerUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* surfaceUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* ledgerUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* surfacePlanetPatchUploadBuffer = nullptr;
    SDL_GPUTransferBuffer* probeHorizonSeamPatchUploadBuffer = nullptr;
    SDL_GPUTransferBuffer* surfaceAnchorInteriorUploadBuffer = nullptr;
    ProbeHorizonSeamPatchCache probeHorizonSeamPatchCache{};
    std::array<SDL_GPUTransferBuffer*, kProbeRingSlotCount> probeDownloadBuffers{nullptr, nullptr, nullptr, nullptr};
    SDL_GPUTransferBuffer* planetDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetMantleLayerDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* surfaceDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* ledgerDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* surfaceAnchorInteriorDownloadBuffer = nullptr;

    std::array<SDL_GPUFence*, kProbeRingSlotCount> probeFences{nullptr, nullptr, nullptr, nullptr};
    std::array<std::uint64_t, kProbeRingSlotCount> probeSequences{0ULL, 0ULL, 0ULL, 0ULL};
    std::array<ProbeSlotDispatchMetadata, kProbeRingSlotCount> probeSlotMeta{};
    std::uint64_t nextProbeSequence = 1ULL;
    std::uint64_t publishedProbeSequence = 0ULL;
    std::uint32_t lastDispatchedProbeSlot = 0U;
    bool lastDispatchedIncludedProbe = false;
    std::uint64_t surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    SDL_GPUFence* pendingPlanetReadbackFence = nullptr;
    // Unowned submission fences retained until GPU completion before SDL_ReleaseGPUFence.
    // On SDL3 D3D12 (3.4.20), SDL_SubmitGPUCommandBufferAndAcquireFence sets autoReleaseFence = false
    // without incrementing referenceCount beyond 1, so releasing an unsignaled fence returns it to
    // availableFences while the command buffer is still in flight, aliasing later submissions onto the
    // same ID3D12Fence and triggering premature command-allocator/buffer cleanup (#107).
    std::vector<SDL_GPUFence*> pendingRetiredSubmissionFences;
    // Per-submission replay timing records bound directly to each replay command buffer's GPU fence (#130).
    std::vector<PendingReplayTimingSubmission> pendingReplayTimingSubmissions;
    PlanetReadbackMetadata pendingPlanetReadback{};
    std::uint64_t nextPlanetReadbackGeneration = 1ULL;
    std::uint64_t publishedPlanetReadbackGeneration = 0ULL;
    bool deferredPlanetReadbackRequested = false; // Retains forced/jump readback when an earlier fence is pending (#87)
    std::optional<PlanetReadbackMetadata> recordedPlanetReadback;
    std::uint32_t nextProbeBufferIndex = 0U;

    std::uint32_t planetCellCount = 0U;
    std::uint32_t planetEdgeCount = 0U;
    std::uint32_t planetGlobeVertexCount = 0U;
    std::uint32_t orbitalGlobeBoundsCount = 0U;
    double planetLaplacianSpectralBoundPerSquareMeter = 0.0;
    PlanetMantleDiffusionChebyshevCache planetMantleDiffusionChebyshevCache{};
    std::uint32_t activePlanetBufferIndex = 0U;
    // Protects the committed pre-command-buffer planet/mantle slot across multi-pass command buffers
    // (such as Reset + Jump) so even an executed command buffer whose submission returns a null fence
    // never overwrites committed pre-frame GPU planet or mantle buffers (#134).
    std::uint32_t protectedPreRecordPlanetBufferIndex = kPlanetBufferSlotCount;
    std::uint32_t activeSurfaceBufferIndex = 0U;
    // Protects committed pre-command-buffer surface, boundary-ledger, and anchor-interior slots across
    // multi-pass command buffers (such as Reset + live microsteps or Reset + shift) so even an executed
    // command buffer whose submission returns a null fence never overwrites committed pre-frame GPU state (#134).
    std::uint32_t protectedPreRecordSurfaceBufferIndex = kSurfaceBufferSlotCount;
    std::uint32_t activeDomainBoundaryLedgerBufferIndex = 0U;
    std::uint32_t protectedPreRecordDomainBoundaryLedgerBufferIndex = kDomainBoundaryLedgerBufferSlotCount;
    std::uint32_t activeSurfaceAnchorInteriorBufferIndex = 0U;
    std::uint32_t protectedPreRecordSurfaceAnchorInteriorBufferIndex = kSurfaceAnchorInteriorBufferSlotCount;
    // A failed copy preflight invalidates its recording even if SDL submits other passes successfully.
    SDL_GPUCommandBuffer* failedSurfaceWriteCommandBuffer = nullptr;
    SDL_GPUCommandBuffer* activeRecordingCommandBuffer = nullptr; // Command buffer holding unsubmitted planet writes (#87)
    derivean::simulation::time::SimulationClock preRecordPlanetClock{};
    double preRecordPlanetElapsedSeconds = 0.0;                   // Submitted planet epoch before activeRecordingCommandBuffer
    std::uint64_t preRecordPlanetStepCount = 0ULL;
    double preRecordPlanetContinuumStepDurationSeconds = 0.0;
    derivean::simulation::time::SimulationClock gpuPlanetCommittedClock{};
    double gpuPlanetCommittedElapsedSeconds = 0.0;                // Recorded planet epoch including activeRecordingCommandBuffer (#87)
    std::uint64_t gpuPlanetCommittedStepCount = 0ULL;
    double planetContinuumStepDurationSeconds = 0.0;

    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};

    engine::gpu::GpuSurfaceProbeResult latestProbeResult{};
    std::vector<engine::gpu::GpuPlanetCellState> planetReadbackScratch;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerReadbackScratch;
    derivean::simulation::pipeline::CompiledProductionSimulationPlan executionPlan{};
    SimulationExecutionDispatchTrace executionDispatchTrace{};
};

inline SDL_GPUBuffer* activeDomainBoundaryLedgerBuffer(const GpuSimulationResources& resources) noexcept {
    return resources.domainBoundaryLedgerBuffers[resources.activeDomainBoundaryLedgerBufferIndex];
}

inline SDL_GPUBuffer* activeSurfaceAnchorInteriorBuffer(const GpuSimulationResources& resources) noexcept {
    return resources.surfaceAnchorInteriorBuffers[resources.activeSurfaceAnchorInteriorBufferIndex];
}

inline std::uint32_t selectWritablePlanetBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U; candidateIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++candidateIndex) {
        if (candidateIndex != resources.activePlanetBufferIndex &&
            candidateIndex != resources.protectedPreRecordPlanetBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activePlanetBufferIndex + 1U) % GpuSimulationResources::kPlanetBufferSlotCount;
}

inline std::uint32_t selectWritableSurfaceBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U;
         candidateIndex < GpuSimulationResources::kSurfaceBufferSlotCount;
         ++candidateIndex) {
        if (candidateIndex != resources.activeSurfaceBufferIndex &&
            candidateIndex != resources.protectedPreRecordSurfaceBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activeSurfaceBufferIndex + 1U) % GpuSimulationResources::kSurfaceBufferSlotCount;
}

inline std::uint32_t selectWritableDomainBoundaryLedgerBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U;
         candidateIndex < GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
         ++candidateIndex) {
        if (candidateIndex != resources.activeDomainBoundaryLedgerBufferIndex &&
            candidateIndex != resources.protectedPreRecordDomainBoundaryLedgerBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activeDomainBoundaryLedgerBufferIndex + 1U) %
           GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
}

inline std::uint32_t selectWritableSurfaceAnchorInteriorBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U;
         candidateIndex < GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
         ++candidateIndex) {
        if (candidateIndex != resources.activeSurfaceAnchorInteriorBufferIndex &&
            candidateIndex != resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activeSurfaceAnchorInteriorBufferIndex + 1U) %
           GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
}

inline bool isFenceReferencedByProbeRing(const GpuSimulationResources& resources, SDL_GPUFence* fence) noexcept {
    if (fence == nullptr) {
        return false;
    }
    for (SDL_GPUFence* probeFence : resources.probeFences) {
        if (probeFence == fence) {
            return true;
        }
    }
    return false;
}

inline bool isFenceReferencedByReplayTiming(const GpuSimulationResources& resources, const SDL_GPUFence* fence) noexcept {
    if (fence == nullptr) {
        return false;
    }
    for (const PendingReplayTimingSubmission& submission : resources.pendingReplayTimingSubmissions) {
        if (submission.submissionFence == fence) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::render::simulation
