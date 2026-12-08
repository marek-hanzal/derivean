#pragma once

#include <cstdint>

namespace derivean::simulation::surface {

// Cell addresses are half-open. Vertex addresses include both ends, including 2^32 at maximum resolution.
struct SphereSurfaceFaceCoordinate {
    std::uint64_t coordinateU;
    std::uint64_t coordinateV;
    std::uint32_t cubeFaceIndex;

    bool operator==(const SphereSurfaceFaceCoordinate&) const = default;
};

} // namespace derivean::simulation::surface
