#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "pipeline/type/CompiledProductionSimulationPlan.hpp"
#include "planet/atmosphere/type/AtmosphereDynamicsWaveSpeedBound.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionChebyshevCache.hpp"
#include "readback/type/PlanetReadbackMetadata.hpp"
#include "frame/type/SimulationExecutionDispatchTrace.hpp"
#include "time/type/SimulationClock.hpp"
#include "frame/type/FrameSubmissionRollbackSnapshot.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>
#include <vector>

namespace derivean::render::simulation {

// Plain POD handle container for GPU Compute pipelines, VRAM storage buffers, transfer staging buffers,
// ping-pong indices, and async readback fences owned by GpuSimulationEngine.
struct GpuSimulationResources {
    SDL_GPUDevice* gpuDevice = nullptr;

    SDL_GPUComputePipeline* planetEdgeFluxPipeline = nullptr;
    SDL_GPUComputePipeline* planetCellUpdatePipeline = nullptr;
    SDL_GPUComputePipeline* planetRadiativeJumpPipeline = nullptr;
    SDL_GPUComputePipeline* planetMantleDiffusionInitializePipeline = nullptr;
    SDL_GPUComputePipeline* planetMantleDiffusionStepPipeline = nullptr;
    SDL_GPUComputePipeline* planetAtmosphereEdgeFluxPipeline = nullptr;
    SDL_GPUComputePipeline* planetAtmosphereCellUpdatePipeline = nullptr;
    SDL_GPUComputePipeline* planetAtmosphereTracerEdgeFluxPipeline = nullptr;
    SDL_GPUComputePipeline* planetAtmosphereTracerLimiterPipeline = nullptr;
    SDL_GPUComputePipeline* planetAtmosphereTracerCellUpdatePipeline = nullptr;
    static constexpr std::uint32_t kPlanetBufferSlotCount = 3U;
    SDL_GPUBuffer* materialTableBuffer = nullptr;
    SDL_GPUBuffer* planetEdgeBuffer = nullptr;
    SDL_GPUBuffer* planetDelaunayTopologyBuffer = nullptr;
    SDL_GPUBuffer* planetTopologyBuffer = nullptr;
    SDL_GPUBuffer* planetGlobeVertexBuffer = nullptr;
    SDL_GPUBuffer* orbitalGlobeBoundsBuffer = nullptr;
    SDL_GPUBuffer* planetEdgeFluxBuffer = nullptr;
    SDL_GPUBuffer* planetAtmosphereEdgeFluxBuffer = nullptr;
    SDL_GPUBuffer* planetAtmosphereStageBuffer = nullptr;
    SDL_GPUBuffer* planetAtmospherePeakWaveSpeedBuffer = nullptr;
    SDL_GPUBuffer* planetAtmosphereTracerEdgeFluxBuffer = nullptr;
    SDL_GPUBuffer* planetAtmosphereTracerLimiterBuffer = nullptr;
    SDL_GPUBuffer* planetAtmosphereTracerStageBuffer = nullptr;
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetCellStateBuffers{nullptr, nullptr, nullptr};
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetMantleLayerBuffers{nullptr, nullptr, nullptr};
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetAtmosphereCellStateBuffers{nullptr, nullptr, nullptr};
    std::array<SDL_GPUBuffer*, kPlanetBufferSlotCount> planetAtmosphereTracerCellStateBuffers{nullptr, nullptr, nullptr};
    SDL_GPUBuffer* planetMantleDiffusionStencilBuffer = nullptr;
    SDL_GPUBuffer* planetMantleDiffusionFirstTermBuffer = nullptr;
    std::array<SDL_GPUBuffer*, 3> planetMantleDiffusionTermBuffers{nullptr, nullptr, nullptr};
    SDL_GPUBuffer* planetMantleDiffusionAccumulationBuffer = nullptr;
    static constexpr std::size_t kMaximumInFlightRetiredSubmissionFences = 16U;

    SDL_GPUTransferBuffer* planetUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* planetMantleLayerUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmosphereUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmospherePeakWaveSpeedZeroUploadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmosphereTracerUploadStagingBuffer = nullptr;
    SDL_GPUTransferBuffer* planetDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetMantleLayerDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmosphereDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmospherePeakWaveSpeedDownloadBuffer = nullptr;
    SDL_GPUTransferBuffer* planetAtmosphereTracerDownloadBuffer = nullptr;
    SDL_GPUFence* pendingPlanetReadbackFence = nullptr;
    SDL_GPUFence* pendingOrbitalTimeJumpFence = nullptr;

    // Unowned submission fences retained until GPU completion before SDL_ReleaseGPUFence.
    // On SDL3 D3D12 (3.4.20), SDL_SubmitGPUCommandBufferAndAcquireFence sets autoReleaseFence = false
    // without incrementing referenceCount beyond 1, so releasing an unsignaled fence returns it to
    // availableFences while the command buffer is still in flight, aliasing later submissions onto the
    // same ID3D12Fence and triggering premature command-allocator/buffer cleanup (#107).
    std::vector<SDL_GPUFence*> pendingRetiredSubmissionFences;
    PlanetReadbackMetadata pendingPlanetReadback{};
    std::uint64_t nextPlanetReadbackGeneration = 1ULL;
    std::uint64_t publishedPlanetReadbackGeneration = 0ULL;
    bool deferredPlanetReadbackRequested = false; // Retains forced/jump readback when an earlier fence is pending (#87)
    std::optional<PlanetReadbackMetadata> recordedPlanetReadback;

    std::uint32_t planetCellCount = 0U;
    std::uint32_t planetDelaunayTriangleCount = 0U;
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
    // Tracks the triple-buffered atmosphere slot independently so N-substep dynamics ping-pong cleanly
    // across the two writable slots while keeping the pre-record rollback slot frozen (#384, #299).
    std::uint32_t activePlanetAtmosphereBufferIndex = 0U;
    std::uint32_t protectedPreRecordPlanetAtmosphereBufferIndex = kPlanetBufferSlotCount;
    std::uint32_t activePlanetAtmosphereTracerBufferIndex = 0U;
    std::uint32_t protectedPreRecordPlanetAtmosphereTracerBufferIndex = kPlanetBufferSlotCount;
    FrameSubmissionRollbackSnapshot pendingFrameSubmission{};
    SDL_GPUCommandBuffer* activeRecordingCommandBuffer = nullptr; // Command buffer holding unsubmitted planet writes (#87)
    derivean::simulation::time::SimulationClock preRecordPlanetClock{};
    double preRecordPlanetElapsedSeconds = 0.0;                   // Submitted planet epoch before activeRecordingCommandBuffer
    std::uint64_t preRecordPlanetStepCount = 0ULL;
    double preRecordPlanetContinuumStepDurationSeconds = 0.0;
    double preRecordAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    double preRecordObservedGpuPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    derivean::simulation::time::SimulationClock gpuPlanetCommittedClock{};
    double gpuPlanetCommittedElapsedSeconds = 0.0;                // Recorded planet epoch including activeRecordingCommandBuffer (#87)
    std::uint64_t gpuPlanetCommittedStepCount = 0ULL;
    double planetContinuumStepDurationSeconds = 0.0;
    double planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    double observedGpuPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    bool planetAtmospherePeakWaveSpeedTelemetryValid = false;
    bool preRecordHasActiveAirborneOrPendingAtmosphereTracer = false;
    bool hasActiveAirborneOrPendingAtmosphereTracer = false;
    derivean::simulation::planet::AtmosphereDynamicsWaveSpeedBound cachedAtmosphereDynamicsSpeedBound{};

    std::vector<engine::gpu::GpuPlanetCellState> planetReadbackScratch;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerReadbackScratch;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> planetAtmosphereReadbackScratch;
    std::vector<engine::gpu::GpuPlanetAtmosphereTracerCellState> planetAtmosphereTracerReadbackScratch;
    derivean::simulation::pipeline::CompiledProductionSimulationPlan executionPlan{};
    SimulationExecutionDispatchTrace executionDispatchTrace{};
};

inline std::uint32_t selectWritablePlanetBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U; candidateIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++candidateIndex) {
        if (candidateIndex != resources.activePlanetBufferIndex &&
            candidateIndex != resources.protectedPreRecordPlanetBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activePlanetBufferIndex + 1U) % GpuSimulationResources::kPlanetBufferSlotCount;
}

inline std::uint32_t selectWritablePlanetAtmosphereBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U; candidateIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++candidateIndex) {
        if (candidateIndex != resources.activePlanetAtmosphereBufferIndex &&
            candidateIndex != resources.protectedPreRecordPlanetAtmosphereBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activePlanetAtmosphereBufferIndex + 1U) % GpuSimulationResources::kPlanetBufferSlotCount;
}

inline std::uint32_t selectWritablePlanetAtmosphereTracerBufferIndex(const GpuSimulationResources& resources) noexcept {
    for (std::uint32_t candidateIndex = 0U; candidateIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++candidateIndex) {
        if (candidateIndex != resources.activePlanetAtmosphereTracerBufferIndex &&
            candidateIndex != resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex) {
            return candidateIndex;
        }
    }
    return (resources.activePlanetAtmosphereTracerBufferIndex + 1U) % GpuSimulationResources::kPlanetBufferSlotCount;
}

} // namespace derivean::render::simulation
