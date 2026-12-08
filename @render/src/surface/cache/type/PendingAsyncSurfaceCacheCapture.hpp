#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "thermal/type/SurfaceAnchorInteriorColumn.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Tracks a non-blocking GPU->RAM capture of a departing surface region across budgeted replay frames
// so preparePendingSurfaceTransition never stalls on a synchronous full-region download or memcpy (#111).
struct PendingAsyncSurfaceCacheCapture {
    static constexpr std::size_t kCellsPerHarvestSlice =
        (8U * 1024U * 1024U) / sizeof(engine::gpu::GpuSurfaceCellState);

    bool isActive = false;
    bool isDownloadSignaled = false;
    bool hasHarvestedLedgerAndInterior = false;
    bool isAppendedSlot = false;
    bool harvestedSliceThisFrame = false;
    SDL_GPUFence* downloadFence = nullptr;
    std::size_t targetCacheSlotIndex = 0U;
    std::size_t copiedCellCount = 0U;
    double planetRadiusMeters = 0.0;
    engine::voxel::SurfaceAnchor departingAnchor{};
    std::uint64_t savedCompletedStepCount = 0ULL;
    double savedElapsedTimeSeconds = 0.0;
    std::uint64_t cacheAccessSequenceNumber = 0ULL;
    std::size_t departingShiftCount = 0U;
    std::uint64_t departingMaximumModificationIdentifier = 0ULL;
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializedModificationCounts;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> harvestedBoundaryLedger{};
    SurfaceAnchorInteriorColumn harvestedInteriorColumn{};
    derivean::simulation::time::SimulationClock savedElapsedClock{};
};

} // namespace derivean::render::simulation
