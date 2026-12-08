#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "simulation/service/ReplayFenceTimingObserver.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/ResidentReplayMemoryAccounting.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::simulation {

// Thin RAII facade owning GPU simulation resources and delegating planet compute, surface compute,
// transfers, and landing persistence/replay to focused free-function modules.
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

    void preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState);

    // Snapshots the frame for rollback and reports whether simulation steps can be recorded.
    bool beginFrameSubmission(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState
    );

    bool dispatchFrameSimulation(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double stepDeltaSeconds,
        const glm::vec3& cameraRayOriginMeters,
        const glm::vec3& cameraRayDirectionUnit,
        bool requestPlanetDiagnosticsReadback
    );

    void dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    void dispatchRadiativeTimeJump(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double jumpDeltaSeconds
    );
    // Advances orbit-only planetary evolution within the per-frame GPU work and canonical step limits.
    std::uint32_t dispatchOrbitalTimeWarpBudget(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double frameDeltaSeconds,
        std::uint32_t maxMacroStepsPerFrame = 8U
    );

    bool downloadActiveSurfaceStates(std::vector<engine::gpu::GpuSurfaceCellState>& outStates) const;
    // Pass the open frame to inspect its last submitted planet and mantle pair.
    bool downloadActivePlanetAndMantleStates(
        std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
        std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputPlanetMantleLayerStates,
        SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
    ) const;
    bool uploadSurfaceStatesBlocking(std::span<const engine::gpu::GpuSurfaceCellState> states);
    bool downloadSurfaceBoundaryLedger(
        std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
    ) const;
    bool uploadSurfaceBoundaryLedgerBlocking(
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
    );
    bool syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState);
    bool applyLocalSurfaceModification(
        engine::world::SimulationWorldState& worldState,
        const engine::voxel::SurfaceLocalModification& modification
    );

    void trackSubmittedFence(
        SDL_GPUFence* submittedFence,
        bool includedPlanetDiagnosticsCopy,
        engine::world::SimulationWorldState* worldState = nullptr
    ) noexcept;
    void pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion);

    bool hasUnresolvedFrameSubmission() const noexcept {
        return persistence_.pendingFrameSubmissionSnapshot.isValid ||
            resources_.activeRecordingCommandBuffer != nullptr;
    }

    bool isSurfaceTransitionInProgress() const noexcept { return persistence_.replayState.isActive; }
    bool isAsyncSurfaceCacheCaptureInProgress() const noexcept {
        return persistence_.pendingAsyncCacheCapture.isActive;
    }
    std::size_t pendingAsyncSurfaceCacheCopiedBytes() const noexcept {
        return persistence_.pendingAsyncCacheCapture.isActive
            ? (persistence_.pendingAsyncCacheCapture.copiedCellCount * sizeof(engine::gpu::GpuSurfaceCellState))
            : 0U;
    }
    std::uint32_t replayStepBudgetPerFrame() const noexcept { return persistence_.replayStepBudgetPerFrame; }
    void setReplayStepBudgetPerFrame(std::uint32_t stepBudget) noexcept {
        persistence_.replayStepBudgetPerFrame = (stepBudget > 0U) ? stepBudget : 1U;
    }
    std::size_t retainedShiftHistoryBytes() const noexcept;
    ResidentReplayMemoryAccounting residentReplayMemoryAccounting() const noexcept;
    std::size_t activeRegionShiftCount() const noexcept {
        return persistence_.activeRegionHistory.appliedShifts.size();
    }
    std::size_t pendingRetiredSubmissionFenceCount() const noexcept {
        return resources_.pendingRetiredSubmissionFences.size();
    }
    std::size_t pendingReplayTimingSubmissionCount() const noexcept {
        return resources_.pendingReplayTimingSubmissions.size();
    }
    double smoothedReplayMillisecondsPerPhysicsEvent() const noexcept {
        return persistence_.smoothedMillisecondsPerPhysicsEvent;
    }
    std::uint64_t completedReplayTimingSampleCount() const noexcept {
        return persistence_.completedReplayTimingSampleCount;
    }
    std::uint32_t lastRecordedReplayEventCount() const noexcept {
        return persistence_.replayState.lastRecordedReplayEventCount;
    }
    std::uint32_t lastRecordedReplayPhysicsEventCount() const noexcept {
        return persistence_.replayState.lastRecordedReplayPhysicsEventCount;
    }

    SDL_GPUBuffer* activePlanetCellStateBuffer() const noexcept {
        return resources_.planetCellStateBuffers[resources_.activePlanetBufferIndex];
    }
    SDL_GPUBuffer* activePlanetMantleLayerBuffer() const noexcept {
        return resources_.planetMantleLayerBuffers[resources_.activePlanetBufferIndex];
    }
    SDL_GPUBuffer* planetGlobeVertexBuffer() const noexcept { return resources_.planetGlobeVertexBuffer; }
    SDL_GPUBuffer* orbitalGlobeBoundsBuffer() const noexcept { return resources_.orbitalGlobeBoundsBuffer; }
    std::uint32_t orbitalGlobeBoundsCount() const noexcept { return resources_.orbitalGlobeBoundsCount; }
    std::uint32_t planetGlobeVertexCount() const noexcept { return resources_.planetGlobeVertexCount; }
    SDL_GPUBuffer* activeSurfaceCellStateBuffer() const noexcept {
        return resources_.surfaceCellStateBuffers[resources_.activeSurfaceBufferIndex];
    }
    const engine::voxel::SurfaceAnchor& residentSurfaceAnchor() const noexcept {
        return persistence_.activeRegionHistory.currentAnchor;
    }
    SDL_GPUBuffer* materialTableBuffer() const noexcept { return resources_.materialTableBuffer; }
    glm::uvec4 rigidSurfaceMaterialSlots() const noexcept { return resources_.rigidSurfaceMaterialSlots; }
    const engine::gpu::GpuSurfaceProbeResult& latestProbeResult() const noexcept {
        return resources_.latestProbeResult;
    }
    const derivean::simulation::pipeline::CompiledProductionSimulationPlan& compiledExecutionPlan() const noexcept {
        return resources_.executionPlan;
    }
    const SimulationExecutionDispatchTrace& executionDispatchTrace() const noexcept {
        return resources_.executionDispatchTrace;
    }
    glm::vec4 domainShiftRemainderEastMeters() const noexcept {
        return glm::vec4{
            static_cast<float>(resources_.domainShiftRemainderEastMeters[0]),
            static_cast<float>(resources_.domainShiftRemainderEastMeters[1]),
            static_cast<float>(resources_.domainShiftRemainderEastMeters[2]),
            static_cast<float>(resources_.domainShiftRemainderEastMeters[3]),
        };
    }
    glm::vec4 domainShiftRemainderNorthMeters() const noexcept {
        return glm::vec4{
            static_cast<float>(resources_.domainShiftRemainderNorthMeters[0]),
            static_cast<float>(resources_.domainShiftRemainderNorthMeters[1]),
            static_cast<float>(resources_.domainShiftRemainderNorthMeters[2]),
            static_cast<float>(resources_.domainShiftRemainderNorthMeters[3]),
        };
    }

private:
    GpuSimulationResources resources_{};
    mutable SurfaceRegionPersistenceState persistence_{};
    ReplayFenceTimingObserver replayTimingObserver_{};
};

// Operations on the GPU simulation state at the command-buffer boundary.
bool beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

bool dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
);

void trackSubmittedFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState = nullptr
) noexcept;

bool harvestCompletedProbeSlots(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion,
    std::uint32_t singleSlot = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount)
) noexcept;

} // namespace derivean::render::simulation
