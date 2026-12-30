#pragma once

#include <cstdint>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelRecord (16 bytes, 4 x uint32, zero bare float3, identical stride across Metal/DXIL/SPIR-V).
// Brick-local quantized position (11-10-11 bits over [-0.5*edge, +1.5*edge]) reconstructs exact chart position using
// brickSlotOriginBuffer[surfelPoolIndex >> 6], cutting surfel pool VRAM from 75.00 MiB to 50.00 MiB (-25.00 MiB).
struct GpuSurfelRecord {
    std::uint32_t packedBrickLocalPosition = 0U;
    std::uint32_t packedChartNormalSnorm16x2 = 0U;
    std::uint32_t packedGeometryAndFlags = 0U;
    std::uint32_t packedOpticsAndCompliance = 0U;
};

static_assert(sizeof(GpuSurfelRecord) == 16U && alignof(GpuSurfelRecord) == 4U);

} // namespace derivean::render::gpuSurfels
