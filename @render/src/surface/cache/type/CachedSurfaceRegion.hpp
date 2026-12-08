#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "thermal/type/SurfaceAnchorInteriorColumn.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

struct CachedSurfaceRegion {
    engine::voxel::SurfaceAnchor surfaceAnchor{};
    std::uint64_t savedCompletedStepCount = 0ULL;
    std::size_t savedShiftCount = 0U;
    std::uint64_t savedMaximumModificationIdentifier = 0ULL;
    double savedElapsedTimeSeconds = 0.0;
    std::uint64_t lastUsedSequenceNumber = 0ULL;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> boundaryLedger{};
    SurfaceAnchorInteriorColumn interiorColumn{};
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCellStates;
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializedModificationCounts;
    bool hasValidSnapshot = true;
    bool isAsyncCaptureInProgress = false;
    derivean::simulation::time::SimulationClock savedElapsedClock{};
};

} // namespace derivean::render::simulation
