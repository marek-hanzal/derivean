#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::simulation {

// Pre-record frame submission state captured once per open GPU command buffer before encoding
// planet steps, radiative jumps, live shifts, or replay batches so a cancelled or failed GPU
// submission rolls back committed timeline events, planet buffer ownership/epoch, surface buffer
// ownership/remainders, probe ring cursor, and shift history (#107).
struct FrameSubmissionRollbackSnapshot {
    bool isValid = false;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    std::size_t committedSimulationEventCount = 0U;
    std::uint32_t activePlanetBufferIndex = 0U;
    double gpuPlanetCommittedElapsedSeconds = 0.0;
    std::uint64_t gpuPlanetCommittedStepCount = 0ULL;
    double lastPlanetStepDeltaSeconds = 0.0;
    bool deferredPlanetReadbackRequested = false;
    std::uint64_t nextPlanetReadbackGeneration = 1ULL;
    std::uint32_t activeSurfaceBufferIndex = 0U;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    std::uint32_t nextProbeBufferIndex = 0U;
    bool deferReplayWorkThisFrame = false;
    std::size_t activeRegionAppliedShiftCount = 0U;
    engine::voxel::SurfaceAnchor activeRegionCurrentAnchor{};
};

} // namespace derivean::render::simulation
