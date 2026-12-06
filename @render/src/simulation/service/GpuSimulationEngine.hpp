#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "simulation/type/CachedSurfaceRegion.hpp"
#include "simulation/type/CommittedSimulationEvent.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::render::simulation {

// RAII owner for all GPU Compute simulation pipelines (global SCVT planet + 1,048,576-cell
// 4-domain two-way coupled surface continuum), GPU MaterialTable, boundary accounting ledger,
// LRU region cache with exact step-history replay, and async readback.
class GpuSimulationEngine {
public:
    GpuSimulationEngine() = default;
    ~GpuSimulationEngine();

    GpuSimulationEngine(const GpuSimulationEngine&) = delete;
    GpuSimulationEngine& operator=(const GpuSimulationEngine&) = delete;

    bool initialize(
        const device::GraphicsDevice& graphicsDevice,
        engine::world::SimulationWorldState& worldState
    );
    void shutdown() noexcept;

    // Handles distant planetary landing switches before acquiring the frame command buffer:
    // caches the departing live GPU region + boundary ledger, restores + replays exact committed
    // step history for visited regions, or initializes unvisited regions from live GPU planet state.
    void preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState);

    // Records any pending resets, coordinate-preserving GPU shifts, global SCVT planet compute passes,
    // substepped 4-domain two-way surface compute passes, GPU crosshair probe, and async readbacks.
    void dispatchFrameSimulation(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double stepDeltaSeconds,
        const glm::vec3& cameraRayOriginMeters,
        const glm::vec3& cameraRayDirectionUnit,
        bool requestPlanetDiagnosticsReadback
    );

    // Production race-free V-cycle two-way AMR coupling with explicit SDL_GPU compute-pass boundaries.
    void dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) const;

    // Instant deep-time Stefan-Boltzmann radiative cooling jump across planet + all 4 live surface domains.
    // Advances worldState.elapsedSimulationSeconds, records the jump in committed history, and conserves energy.
    void dispatchRadiativeTimeJump(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double jumpDeltaSeconds
    );

    // Synchronous readback/upload helpers used for region transitions and external GPU contract tests.
    bool downloadActiveSurfaceStates(std::vector<engine::gpu::GpuSurfaceCellState>& outStates) const;
    bool uploadSurfaceStatesBlocking(std::span<const engine::gpu::GpuSurfaceCellState> states);
    bool downloadSurfaceBoundaryLedger(
        std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
    ) const;
    bool uploadSurfaceBoundaryLedgerBlocking(
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
    );
    bool syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState);

    void trackSubmittedFence(SDL_GPUFence* submittedFence, bool includedPlanetDiagnosticsCopy) noexcept;
    void pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion);

    SDL_GPUBuffer* activePlanetCellStateBuffer() const noexcept {
        return planetCellStateBuffers_[activePlanetBufferIndex_];
    }
    SDL_GPUBuffer* planetGlobeVertexBuffer() const noexcept { return planetGlobeVertexBuffer_; }
    std::uint32_t planetGlobeVertexCount() const noexcept { return planetGlobeVertexCount_; }
    SDL_GPUBuffer* activeSurfaceCellStateBuffer() const noexcept {
        return surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
    }
    SDL_GPUBuffer* materialTableBuffer() const noexcept { return materialTableBuffer_; }
    const engine::gpu::GpuSurfaceProbeResult& latestProbeResult() const noexcept { return latestProbeResult_; }

private:
    void uploadBufferWithinCommandBuffer(
        SDL_GPUCommandBuffer* commandBuffer,
        SDL_GPUBuffer* destinationBuffer,
        SDL_GPUTransferBuffer* uploadStagingBuffer,
        const void* sourceDataPointer,
        std::uint32_t byteCount
    ) const;
    void dispatchLedgerAccumulation(
        SDL_GPUCommandBuffer* commandBuffer,
        std::uint32_t targetDomainIndex,
        std::uint32_t scratchStartOffset,
        std::uint32_t scratchEntryCount
    ) const;
    void dispatchSurfaceCouplingPair(
        SDL_GPUCommandBuffer* commandBuffer,
        std::uint32_t fineDomainIndex,
        std::uint32_t coarseDomainIndex,
        std::uint32_t couplingDirection
    ) const;
    void dispatchSurfacePhysicsSubsteps(
        SDL_GPUCommandBuffer* commandBuffer,
        const engine::world::SimulationWorldState& worldState,
        double stepDeltaSeconds
    );
    void dispatchPlanetRadiativeCoolingPass(
        SDL_GPUCommandBuffer* commandBuffer,
        const engine::world::SimulationWorldState& worldState,
        double jumpDeltaSeconds
    ) const;
    void dispatchSurfaceRadiativeCoolingPass(
        SDL_GPUCommandBuffer* commandBuffer,
        const engine::world::SimulationWorldState& worldState,
        double jumpDeltaSeconds
    ) const;
    void applyPlanetSnapshotToWorldState(
        engine::world::SimulationWorldState& worldState,
        std::span<const engine::gpu::GpuPlanetCellState> snapshot
    ) const;

    SDL_GPUDevice* gpuDevice_ = nullptr;

    SDL_GPUComputePipeline* planetEdgeFluxPipeline_ = nullptr;
    SDL_GPUComputePipeline* planetCellUpdatePipeline_ = nullptr;
    SDL_GPUComputePipeline* planetRadiativeJumpPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidStepPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceRadiativeJumpPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidCouplePipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidShiftPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceLedgerAccumulatePipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceProbePipeline_ = nullptr;

    SDL_GPUBuffer* materialTableBuffer_ = nullptr;
    SDL_GPUBuffer* planetEdgeBuffer_ = nullptr;
    SDL_GPUBuffer* planetTopologyBuffer_ = nullptr;
    SDL_GPUBuffer* planetGlobeVertexBuffer_ = nullptr;
    SDL_GPUBuffer* planetEdgeFluxBuffer_ = nullptr;
    std::array<SDL_GPUBuffer*, 2> planetCellStateBuffers_{nullptr, nullptr};
    std::array<SDL_GPUBuffer*, 2> surfaceCellStateBuffers_{nullptr, nullptr};
    SDL_GPUBuffer* groupFluxScratchBuffer_ = nullptr;
    SDL_GPUBuffer* domainBoundaryLedgerBuffer_ = nullptr;
    SDL_GPUBuffer* probeOutputBuffer_ = nullptr;

    SDL_GPUTransferBuffer* planetUploadStagingBuffer_ = nullptr;
    SDL_GPUTransferBuffer* surfaceUploadStagingBuffer_ = nullptr;
    SDL_GPUTransferBuffer* ledgerUploadStagingBuffer_ = nullptr;
    std::array<SDL_GPUTransferBuffer*, 2> probeDownloadBuffers_{nullptr, nullptr};
    SDL_GPUTransferBuffer* planetDownloadBuffer_ = nullptr;
    SDL_GPUTransferBuffer* surfaceDownloadBuffer_ = nullptr;
    SDL_GPUTransferBuffer* ledgerDownloadBuffer_ = nullptr;

    SDL_GPUFence* pendingReadbackFence_ = nullptr;
    bool pendingReadbackIncludesPlanetSnapshot_ = false;
    bool lastDispatchedIncludedPlanetSnapshot_ = false;
    std::uint32_t pendingProbeBufferIndex_ = 0U;
    std::uint32_t nextProbeBufferIndex_ = 0U;

    std::uint32_t planetCellCount_ = 0U;
    std::uint32_t planetEdgeCount_ = 0U;
    std::uint32_t planetGlobeVertexCount_ = 0U;
    std::uint32_t activePlanetBufferIndex_ = 0U;
    std::uint32_t activeSurfaceBufferIndex_ = 0U;
    double lastPlanetStepDeltaSeconds_ = 0.016;

    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters_{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters_{0.0, 0.0, 0.0, 0.0};

    std::vector<CommittedSimulationEvent> committedSimulationEvents_;
    double accumulatedSurfaceRadiationSeconds_ = 0.0;
    std::vector<CachedSurfaceRegion> surfaceRegionCache_;
    std::uint64_t cacheAccessSequenceCounter_ = 0ULL;

    engine::gpu::GpuSurfaceProbeResult latestProbeResult_{};
    std::vector<engine::gpu::GpuPlanetCellState> planetReadbackScratch_;
};

} // namespace derivean::render::simulation
