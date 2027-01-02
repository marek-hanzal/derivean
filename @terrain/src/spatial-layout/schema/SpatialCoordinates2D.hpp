#pragma once

#include <cstdint>

namespace derivean::terrain::spatialLayout {

struct SpatialCoordinates2D {
    std::uint32_t coordinateX = 0U;
    std::uint32_t coordinateY = 0U;

    [[nodiscard]] constexpr bool operator==(const SpatialCoordinates2D&) const noexcept = default;
};

} // namespace derivean::terrain::spatialLayout
