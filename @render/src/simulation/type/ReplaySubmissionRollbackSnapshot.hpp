#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Pre-record replay state captured before encoding replay GPU work onto a command buffer so a
// failed or cancelled GPU submission rolls back cursors, departure ledger status, surface buffer
// selection, and domain remainders cleanly (#107).
struct ReplaySubmissionRollbackSnapshot {
    bool isValid = false;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    bool deferReplayWorkThisFrame = false;
    bool awaitingArrivalProbe = false;
    std::uint64_t replayEventCursor = 0ULL;
    std::size_t shiftHistoryCursor = 0U;
    std::size_t modificationHistoryCursor = 0U;
    engine::voxel::SurfaceAnchor replayAnchor{};
    bool hasDepartureBoundaryLedger = false;
    std::uint32_t activeSurfaceBufferIndex = 0U;
    std::uint32_t activeDomainBoundaryLedgerBufferIndex = 0U;
    std::uint32_t activeSurfaceAnchorInteriorBufferIndex = 0U;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    bool isReplayInProgress = false;
    double replayProgressFraction = 0.0;
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> persistentSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> persistentSiteMaterializedModificationCounts;
};

} // namespace derivean::render::simulation
