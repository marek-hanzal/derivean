#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::simulation {

// Plain POD state produced by prepareSurfaceShiftOnScratchBuffers and consumed by
// commitPreparedSurfaceShift so live surface cells, boundary ledger, and anchor interior column
// commit atomically inside one final GPU copy pass (#111).
struct PreparedSurfaceShiftTransaction {
    bool isValid = false;
    bool hasSurfaceDomainShift = false;
    bool hasTargetAnchorInteriorColumn = false;
    std::uint32_t nextSurfaceBufferIndex = 0U;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> updatedRemainderEastMeters{0.0, 0.0, 0.0, 0.0};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> updatedRemainderNorthMeters{0.0, 0.0, 0.0, 0.0};
};

} // namespace derivean::render::simulation
