#pragma once

#include "planet/atmosphere/type/AtmosphereDynamicsWaveSpeedBound.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/time/type/OrbitalTimeJump.hpp"

#include <optional>

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::engine::world {
struct SimulationWorldState;
} // namespace derivean::engine::world

namespace derivean::render::simulation {

struct FrameSubmissionRollbackSnapshot {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    engine::world::SimulationWorldState* worldState = nullptr;

    derivean::simulation::time::SimulationClock worldElapsedSimulationClock{};
    std::uint64_t worldCompletedSimulationSteps = 0ULL;
    double worldMicroStepAccumulatorSeconds = 0.0;
    std::uint32_t worldPendingSingleStepCount = 0U;
    std::optional<engine::world::OrbitalTimeJump> worldOrbitalTimeJump;
    double worldPendingRadiativeTimeJumpSeconds = 0.0;
    bool worldRequiresGpuPlanetReset = false;

    bool recordedPlanetReset = false;
    bool recordedOrbitalTimeJump = false;
    bool simulationRecordingRejected = false;

    std::uint32_t activePlanetBufferIndex = 0U;
    std::uint32_t activePlanetAtmosphereBufferIndex = 0U;
    std::uint32_t activePlanetAtmosphereTracerBufferIndex = 0U;
    derivean::simulation::time::SimulationClock gpuPlanetCommittedClock{};
    double gpuPlanetCommittedElapsedSeconds = 0.0;
    std::uint64_t gpuPlanetCommittedStepCount = 0ULL;
    double planetContinuumStepDurationSeconds = 0.0;
    double planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    double observedGpuPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    derivean::simulation::planet::AtmosphereDynamicsWaveSpeedBound cachedAtmosphereDynamicsSpeedBound{};
    bool hasActiveAirborneOrPendingAtmosphereTracer = false;
    bool deferredPlanetReadbackRequested = false;
};

} // namespace derivean::render::simulation
