#pragma once

#include "replay/type/RecordedSurfaceShift.hpp"
#include "simulation/type/ReplaySubmissionRollbackSnapshot.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"
#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstddef>
#include <vector>

namespace derivean::render::simulation {

struct PendingSurfaceReplayState {
    bool isActive = false;
    bool deferReplayWorkThisFrame = false; // Avoids stacking GPU replay steps onto a frame that already ran a blocking planet sync (#111)
    bool awaitingArrivalProbe = false;     // Defers SurfaceVoxels switch until authoritative GPU SurfaceProbe completes (#112)
    std::uint64_t replayEventCursor = 0ULL;
    std::uint64_t replayStartEventIndex = 0ULL;
    std::size_t replayEventRunIndexHint = 0U;
    std::size_t shiftHistoryCursor = 0U;
    std::size_t replayBaseShiftCount = 0U;
    std::size_t modificationHistoryCursor = 0U;
    engine::voxel::SurfaceAnchor replayAnchor{}; // Replay-owned historical anchor (#81)
    std::vector<RecordedSurfaceShift> replayShifts;
    std::vector<engine::voxel::SurfaceLocalModification> replayModifications;
    bool hasDepartureBoundaryLedger = false;
    std::uint64_t departureLedgerEventIndex = 0ULL;
    std::size_t departureLedgerShiftCount = 0U;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departureBoundaryLedger{};
    ReplaySubmissionRollbackSnapshot pendingSubmissionSnapshot{};
    SDL_GPUCommandBuffer* activeBudgetCommandBuffer = nullptr;
    std::uint32_t executedReplayEventsOnCommandBuffer = 0U;
    std::uint32_t executedPhysicsEventsOnCommandBuffer = 0U;
    std::uint32_t lastDispatchedPhysicsEventCount = 0U;
    std::uint32_t lastRecordedReplayEventCount = 0U;
    std::uint32_t lastRecordedReplayPhysicsEventCount = 0U;
    std::uint64_t lastDispatchedSteadyClockNanoseconds = 0ULL;
};

} // namespace derivean::render::simulation
