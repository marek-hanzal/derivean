#pragma once

#include <cstdint>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelRecord (24 bytes, 6 x uint32, zero bare float3, identical stride across Metal/DXIL/SPIR-V).
struct GpuSurfelRecord {
    std::uint32_t positionEastBits = 0U;
    std::uint32_t positionElevationBits = 0U;
    std::uint32_t positionSouthBits = 0U;
    std::uint32_t packedChartNormalSnorm16x2 = 0U;
    std::uint32_t packedGeometryAndFlags = 0U;
    std::uint32_t packedOpticsAndCompliance = 0U;
};

static_assert(sizeof(GpuSurfelRecord) == 24U && alignof(GpuSurfelRecord) == 4U);

} // namespace derivean::render::gpuSurfels
