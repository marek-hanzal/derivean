#pragma once

#include "camera/type/ViewMode.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SurfaceLandingTransition.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::world {
struct SimulationWorldState;
} // namespace derivean::engine::world

namespace derivean::render::simulation {

// Pre-record frame submission state captured once per open GPU command buffer before encoding
// planet steps, orbital time-warp, radiative jumps, live shifts, or replay batches so a cancelled
// or failed GPU submission atomically rolls back host simulation clocks/schedulers together with
// committed timeline events, planet buffer ownership/epoch, surface buffer ownership/remainders,
// probe ring cursor, and shift history (#107).
struct FrameSubmissionRollbackSnapshot {
    bool isValid = false;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    engine::world::SimulationWorldState* worldState = nullptr;

    derivean::simulation::time::SimulationClock worldElapsedSimulationClock{};
    double worldElapsedSimulationSeconds = 0.0;
    std::uint64_t worldCompletedSimulationSteps = 0ULL;
    double worldMicroStepAccumulatorSeconds = 0.0;
    std::uint32_t worldPendingSingleStepCount = 0U;
    double worldPendingOrbitalWarpSeconds = 0.0;
    double worldPendingContinuousOrbitalWarpSeconds = 0.0;
    bool worldIsPendingOrbitalWarpGeological = false;
    std::uint64_t worldOrbitalMacroEpoch = 0ULL;
    double worldPendingRadiativeTimeJumpSeconds = 0.0;
    double worldPendingGpuShiftEastMeters = 0.0;
    double worldPendingGpuShiftNorthMeters = 0.0;
    engine::world::SurfaceLandingTransition worldPendingSurfaceTransition{};
    engine::camera::ViewMode worldActiveViewMode = engine::camera::ViewMode::OrbitalGlobe;
    bool worldRequiresGpuPlanetReset = false;
    bool worldRequiresGpuSurfaceReset = false;
    derivean::simulation::time::SimulationClock worldLastSynchronizedPlanetClock{};
    double worldLastSynchronizedPlanetTimeSeconds = 0.0;
    std::uint64_t worldActiveSurfaceBufferMacroEpoch = 0ULL;
    float worldPlayerVerticalVelocityMetersPerSecond = 0.0f;
    bool worldPlayerIsGrounded = false;

    bool recordedPlanetReset = false;
    bool recordedSurfaceResetInitialization = false;
    std::uint64_t planetResetPublishedGeneration = 0ULL;

    std::uint64_t committedSimulationEventCount = 0ULL;
    bool hasCommittedEventTailRecordedClock = false;
    derivean::simulation::time::SimulationClock committedEventTailRecordedClock{};
    std::uint32_t activePlanetBufferIndex = 0U;
    derivean::simulation::time::SimulationClock gpuPlanetCommittedClock{};
    double gpuPlanetCommittedElapsedSeconds = 0.0;
    std::uint64_t gpuPlanetCommittedStepCount = 0ULL;
    double planetContinuumStepDurationSeconds = 0.0;
    bool deferredPlanetReadbackRequested = false;
    std::uint64_t publishedPlanetReadbackGeneration = 0ULL;
    std::uint64_t nextPlanetReadbackGeneration = 1ULL;
    std::uint64_t surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    std::uint32_t activeSurfaceBufferIndex = 0U;
    std::uint32_t activeDomainBoundaryLedgerBufferIndex = 0U;
    std::uint32_t activeSurfaceAnchorInteriorBufferIndex = 0U;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    std::uint32_t nextProbeBufferIndex = 0U;
    bool deferReplayWorkThisFrame = false;
    std::size_t activeRegionAppliedShiftCount = 0U;
    engine::voxel::SurfaceAnchor activeRegionCurrentAnchor{};
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> persistentSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> persistentSiteMaterializedModificationCounts;
    std::vector<std::uint64_t> persistentSitePendingOrbitalWarpEventCounts;
};

} // namespace derivean::render::simulation
