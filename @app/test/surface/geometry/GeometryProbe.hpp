#pragma once

#include "surface/geometry/type/GpuSphereSurfaceTile.hpp"

namespace derivean::application::test {

struct alignas(16) GeometryProbe {
    engine::gpu::GpuSphereSurfaceTile tile{};
    engine::gpu::GpuSphereSurfaceTile otherTile{};
    std::array<std::uint32_t, 4> bounds{};
    std::array<std::uint32_t, 4> otherCoordinateAndModes{};
    std::array<float, 2> radiusMeters{};
    std::uint32_t triangleIndex = 0;
    std::uint32_t reserved = 0;
    std::array<float, 4> directionHigh{};
    std::array<float, 4> directionLow{};
};

static_assert(sizeof(GeometryProbe) == 144);

} // namespace derivean::application::test
