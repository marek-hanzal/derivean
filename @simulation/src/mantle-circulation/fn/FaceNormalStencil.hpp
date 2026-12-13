#pragma once

#include "mantle-circulation/schema/FaceNormalStencil.hpp"
#include "world-grid/fn/Panel.hpp"

namespace derivean::simulation::planet {

// Bonaventura & Della Rocca (2018), equation 18a: a centre difference
// includes the transverse slope. Here reconstruct both samples on the
// normal through the arc midpoint, including where the panels rotate.
// The chord between the endpoints is tangent there, so its dot product
// vanishes on the sampling plane. Its length cancels in the weights.
[[nodiscard]] inline FaceNormalStencil faceNormalStencil(const world::WorldGrid& grid, std::uint32_t cell,
                                                         unsigned side) noexcept {
    const auto width = grid.panelWidth;
    if (width == 1) {
        return {cell, cell, cell};
    }
    constexpr std::array<unsigned, 4> startCorner{3, 1, 0, 2};
    const auto& corners = grid.cellPolygonCornerDirections[cell];
    const auto start = startCorner[side];
    const auto tangent = world::subtractVectors(corners[start], corners[(start + 1) % 4]);
    const auto transverse = [&](std::uint32_t column) {
        return world::computeDotProduct(grid.cellDirections[column], tangent);
    };
    // Interpolate at transverse coordinate zero along one panel row or
    // column. Use a one-sided quadratic at its ends, linear for two cells.
    const auto stride = side < 2 ? width : 1u;
    const auto index = cell / stride % width;
    const auto first = index == 0 ? cell + stride : cell - stride;
    const double centerOffset = transverse(cell);
    const double firstOffset = transverse(first);
    const double linearWeight = centerOffset / (centerOffset - firstOffset);
    if (width == 2) {
        return {cell, first, cell, linearWeight};
    }
    const auto second = index + 1 == width ? cell - 2 * stride : cell + (index == 0 ? 2 : 1) * stride;
    const double secondOffset = transverse(second);
    const double firstWeight = linearWeight * secondOffset / (secondOffset - firstOffset);
    const double secondWeight =
        centerOffset * firstOffset / ((secondOffset - centerOffset) * (secondOffset - firstOffset));
    return {cell, first, second, firstWeight, secondWeight};
}

[[nodiscard]] inline double sampleFaceNormal(const FaceNormalStencil& stencil, const auto& value) noexcept {
    // Differences preserve a depth-only profile bit for bit.
    const double center = value(stencil.center);
    return center + stencil.firstWeight * (value(stencil.first) - center) +
           stencil.secondWeight * (value(stencil.second) - center);
}

} // namespace derivean::simulation::planet
