#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::gpu {

struct alignas(16) GpuPlanetDelaunayTriangleTopology {
    std::array<std::array<float, 4>, 3> dualBasisHigh;
    std::array<std::array<float, 4>, 3> dualBasisLow;
    std::array<std::uint32_t, 4> cellIndices;
};

static_assert(sizeof(GpuPlanetDelaunayTriangleTopology) == 112);
static_assert(offsetof(GpuPlanetDelaunayTriangleTopology, dualBasisLow) == 48);
static_assert(offsetof(GpuPlanetDelaunayTriangleTopology, cellIndices) == 96);

} // namespace derivean::engine::gpu
