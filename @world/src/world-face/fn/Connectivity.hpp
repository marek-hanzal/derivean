#pragma once

#include "world-face/schema/FaceRegion.hpp"
#include "world-volume/fn/Coordinates.hpp"

namespace derivean::world {

[[nodiscard]] inline FaceRegion faceRegion(const VolumeAddress& address, unsigned side) noexcept {
    auto bounds = volumeBounds(address);
    const auto axis = side / 2;
    if (side % 2) {
        bounds.lower[axis] = bounds.upper[axis];
    } else {
        bounds.upper[axis] = bounds.lower[axis];
    }
    return {address.block, side, bounds};
}

// Transform a rectangle on one side of a join to the exact integer/dyadic coordinates on the other.
[[nodiscard]] inline std::optional<FaceRegion> acrossFace(const WorldGrid& grid, const FaceRegion& source) noexcept {
    const unsigned axis = source.side / 2;
    const bool positive = source.side % 2;
    const auto coordinate = source.bounds.lower[axis];
    if (coordinate != (positive ? intervalCount(grid, source.block, axis) : 0)) {
        return FaceRegion{source.block, source.side ^ 1u, source.bounds};
    }
    const bool fromCube = source.block == centerBlock;
    const bool toCube = !fromCube && axis == 2;
    if (toCube && positive) {
        return {}; // Outer boundary of the domain.
    }

    const auto sourceAxes = frameAxes(source.block);
    const int outgoing = sourceAxes[axis] * (positive ? 1 : -1);
    const auto panel = static_cast<std::uint32_t>(2 * (std::abs(outgoing) - 1) + (outgoing < 0));
    const auto block = toCube ? centerBlock : panel;
    const auto targetAxes = frameAxes(block);
    unsigned targetAxis = 2;
    if (!fromCube) {
        targetAxis = 0;
        while (std::abs(targetAxes[targetAxis]) != std::abs(sourceAxes[2])) {
            ++targetAxis;
        }
    }
    const bool targetPositive = !fromCube && targetAxes[targetAxis] == sourceAxes[2];
    FaceRegion target{block, 2 * targetAxis + static_cast<unsigned>(targetPositive), {}};
    target.bounds.lower[targetAxis] = target.bounds.upper[targetAxis] = targetPositive ? grid.panelWidth : 0;
    for (unsigned tangent = 0; tangent < 3; ++tangent) {
        if (tangent == axis) {
            continue;
        }
        const bool sharedRadius = !fromCube && !toCube && tangent == 2;
        unsigned destination = sharedRadius ? 2u : 0u;
        if (!sharedRadius) {
            while (std::abs(targetAxes[destination]) != std::abs(sourceAxes[tangent])) {
                ++destination;
            }
        }
        const bool flipped = !sharedRadius && targetAxes[destination] != sourceAxes[tangent];
        target.bounds.lower[destination] =
            flipped ? grid.panelWidth - source.bounds.upper[tangent] : source.bounds.lower[tangent];
        target.bounds.upper[destination] =
            flipped ? grid.panelWidth - source.bounds.lower[tangent] : source.bounds.upper[tangent];
    }
    return target;
}

// Return the base cell touching the plane on the requested side, including interior child faces.
[[nodiscard]] inline VolumeAddress touchingRoot(const FaceRegion& face) noexcept {
    VolumeAddress target{face.block, {}};
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double lower = face.bounds.lower[axis];
        const bool before = axis == face.side / 2 && face.side % 2;
        target.root[axis] = static_cast<std::uint32_t>(before ? std::ceil(lower) - 1. : lower);
    }
    return target;
}

} // namespace derivean::world
