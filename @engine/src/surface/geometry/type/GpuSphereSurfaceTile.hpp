#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::gpu {

struct alignas(16) GpuSphereSurfaceTile {
    // Each consecutive pair is (high, low).
    std::array<float, 4> centerTangents;
    std::array<float, 2> halfCellAngleRadians;
    std::uint32_t cubeFaceIndex;
    std::uint32_t faceBoundaryMask;
};

static_assert(sizeof(GpuSphereSurfaceTile) == 32);
static_assert(offsetof(GpuSphereSurfaceTile, halfCellAngleRadians) == 16);
static_assert(offsetof(GpuSphereSurfaceTile, cubeFaceIndex) == 24);
static_assert(offsetof(GpuSphereSurfaceTile, faceBoundaryMask) == 28);

} // namespace derivean::engine::gpu
