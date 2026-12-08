#pragma once

#include <cstdint>

namespace derivean::simulation::surface {

struct SphereSurfaceTileKey {
    std::uint32_t tileCoordinateU;
    std::uint32_t tileCoordinateV;
    std::uint32_t cubeFaceIndex;

    bool operator==(const SphereSurfaceTileKey&) const = default;
};

} // namespace derivean::simulation::surface
