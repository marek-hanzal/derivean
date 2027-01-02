#pragma once

#include <cstdint>

namespace derivean::render::unifiedFluid {

// Matches Slang GpuFluidParticleGridNode (16 bytes, std140).
// Portable fixed-point integer accumulators for MLS-MPM P2G scatter (Hu et al. 2018) across Metal & D3D12.
struct alignas(16) GpuFluidParticleGridNode {
    std::int32_t massFixedPoint = 0;
    std::int32_t momentumEastFixedPoint = 0;
    std::int32_t momentumUpFixedPoint = 0;
    std::int32_t momentumSouthFixedPoint = 0;
};

static_assert(sizeof(GpuFluidParticleGridNode) == 16U && alignof(GpuFluidParticleGridNode) == 16U);

} // namespace derivean::render::unifiedFluid
