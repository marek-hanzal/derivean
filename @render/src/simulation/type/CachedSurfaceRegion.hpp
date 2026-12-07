#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

struct CachedSurfaceRegion {
    engine::voxel::SurfaceAnchor surfaceAnchor{};
    std::uint64_t savedCompletedStepCount = 0ULL;
    double savedElapsedTimeSeconds = 0.0;
    std::uint64_t lastUsedSequenceNumber = 0ULL;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> domainShiftRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> boundaryLedger{};
    SurfaceAnchorInteriorColumn interiorColumn{};
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCellStates;
    bool hasValidSnapshot = true;
    bool isAsyncCaptureInProgress = false;
    derivean::simulation::time::SimulationClock savedElapsedClock{};
};

} // namespace derivean::render::simulation
