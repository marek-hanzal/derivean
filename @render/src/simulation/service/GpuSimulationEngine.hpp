#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::simulation {

// RAII owner for all GPU Compute simulation pipelines (global SCVT planet + 1,048,576-cell
// 4-domain two-way coupled surface continuum), GPU VRAM ping-pong buffers, and async readback.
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

    // Records any pending planet/surface uploads, GPU shift, global SCVT planet compute passes,
    // substepped 4-domain two-way surface compute passes, GPU crosshair probe, and async readbacks.
    void dispatchFrameSimulation(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double stepDeltaSeconds,
        const glm::vec3& cameraRayOriginMeters,
        const glm::vec3& cameraRayDirectionUnit,
        bool requestPlanetDiagnosticsReadback
    );

    // Transfers ownership of the submitted command buffer fence for non-blocking GPU readback polling.
    void trackSubmittedFence(SDL_GPUFence* submittedFence, bool includedPlanetDiagnosticsCopy) noexcept;

    // Polls completed GPU readbacks without blocking (or waits if waitForCompletion is true),
    // reducing global planet conservation metrics on CPU E-cores.
    void pollCompletedReadbacks(
        engine::world::SimulationWorldState& worldState,
        bool waitForCompletion
    );

    SDL_GPUBuffer* activePlanetCellStateBuffer() const noexcept {
        return planetCellStateBuffers_[activePlanetBufferIndex_];
    }
    SDL_GPUBuffer* planetGlobeVertexBuffer() const noexcept { return planetGlobeVertexBuffer_; }
    std::uint32_t planetGlobeVertexCount() const noexcept { return planetGlobeVertexCount_; }
    SDL_GPUBuffer* activeSurfaceCellStateBuffer() const noexcept {
        return surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
    }
    const engine::gpu::GpuSurfaceProbeResult& latestProbeResult() const noexcept { return latestProbeResult_; }

private:
    void uploadBufferWithinCommandBuffer(
        SDL_GPUCommandBuffer* commandBuffer,
        SDL_GPUBuffer* destinationBuffer,
        SDL_GPUTransferBuffer* uploadStagingBuffer,
        const void* sourceDataPointer,
        std::uint32_t byteCount
    ) const;
    void dispatchSurfaceCouplingPair(
        SDL_GPUCommandBuffer* commandBuffer,
        std::uint32_t fineDomainIndex,
        std::uint32_t coarseDomainIndex,
        std::uint32_t couplingDirection
    ) const;

    SDL_GPUDevice* gpuDevice_ = nullptr;

    SDL_GPUComputePipeline* planetEdgeFluxPipeline_ = nullptr;
    SDL_GPUComputePipeline* planetCellUpdatePipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidStepPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidCouplePipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFluidShiftPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceProbePipeline_ = nullptr;

    SDL_GPUBuffer* planetEdgeBuffer_ = nullptr;
    SDL_GPUBuffer* planetTopologyBuffer_ = nullptr;
    SDL_GPUBuffer* planetGlobeVertexBuffer_ = nullptr;
    SDL_GPUBuffer* planetEdgeFluxBuffer_ = nullptr;
    std::array<SDL_GPUBuffer*, 2> planetCellStateBuffers_{nullptr, nullptr};
    std::array<SDL_GPUBuffer*, 2> surfaceCellStateBuffers_{nullptr, nullptr};
    SDL_GPUBuffer* probeOutputBuffer_ = nullptr;

    SDL_GPUTransferBuffer* planetUploadStagingBuffer_ = nullptr;
    SDL_GPUTransferBuffer* surfaceUploadStagingBuffer_ = nullptr;
    std::array<SDL_GPUTransferBuffer*, 2> probeDownloadBuffers_{nullptr, nullptr};
    SDL_GPUTransferBuffer* planetDownloadBuffer_ = nullptr;

    SDL_GPUFence* pendingReadbackFence_ = nullptr;
    bool pendingReadbackIncludesPlanetSnapshot_ = false;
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

    engine::gpu::GpuSurfaceProbeResult latestProbeResult_{};
    std::vector<engine::gpu::GpuPlanetCellState> planetReadbackScratch_;
};

} // namespace derivean::render::simulation
