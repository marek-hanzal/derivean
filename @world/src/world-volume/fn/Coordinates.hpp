#pragma once

#include "world-grid/fn/Panel.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-volume/schema/VolumeBounds.hpp"

namespace derivean::world {

[[nodiscard]] inline std::uint32_t intervalCount(const WorldGrid& grid, std::uint32_t block, unsigned axis) noexcept {
    if (block == centerBlock || axis != 2) {
        return grid.panelWidth;
    }
    return grid.transitionIntervals + static_cast<std::uint32_t>(grid.sphericalRadiiMeters.size()) - 1;
}

[[nodiscard]] inline VolumeBounds volumeBounds(const VolumeAddress& address) noexcept {
    VolumeBounds bounds;
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double step = std::ldexp(1., -static_cast<int>(levelAlong(address, axis)));
        bounds.lower[axis] = address.root[axis] + address.offset[axis] * step;
        bounds.upper[axis] = bounds.lower[axis] + step;
    }
    return bounds;
}

// For panels use projective coordinates (across,up,1) times a scale in metres.
// The central Cartesian box shares the tangent spacing of its six incoming panels.
[[nodiscard]] inline VolumeBounds metricBounds(const WorldGrid& grid, std::uint32_t block,
                                               VolumeBounds bounds) noexcept {
    const auto length = block == centerBlock ? grid.centerHalfWidthMeters : 1.;
    for (unsigned axis = 0; axis < (block == centerBlock ? 3u : 2u); ++axis) {
        bounds.lower[axis] = length * tangentCoordinate(bounds.lower[axis], grid.panelWidth);
        bounds.upper[axis] = length * tangentCoordinate(bounds.upper[axis], grid.panelWidth);
    }
    return bounds;
}

// Radius along a ray is planeDistance * rayLength + sphericalRadius.
// A linear blend avoids collapsing an angular column to a point at the origin.
[[nodiscard]] inline std::array<double, 2> radialCoefficients(const WorldGrid& grid, double index) noexcept {
    if (index < grid.transitionIntervals) {
        const double fraction = index / grid.transitionIntervals;
        return {grid.centerHalfWidthMeters * (1. - fraction), grid.sphericalRadiiMeters.front() * fraction};
    }
    const double position = index - grid.transitionIntervals;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto inner = std::min(static_cast<std::size_t>(position), radii.size() - 2);
    return {0., std::lerp(radii[inner], radii[inner + 1], position - inner)};
}

// Evaluate a subinterval from its parent thickness. Subtracting two planetary radii
// after interpolation would lose low bits for thin leaves.
[[nodiscard]] inline double scaleThickness(const WorldGrid& grid, const VolumeBounds& bounds,
                                           double rayLength) noexcept {
    const double span = bounds.upper[2] - bounds.lower[2];
    if (bounds.lower[2] < grid.transitionIntervals) {
        return (grid.sphericalRadiiMeters.front() / rayLength - grid.centerHalfWidthMeters) *
               (span / grid.transitionIntervals);
    }
    const auto index = static_cast<std::size_t>(bounds.lower[2]) - grid.transitionIntervals;
    return (grid.sphericalRadiiMeters[index + 1] - grid.sphericalRadiiMeters[index]) * span / rayLength;
}

} // namespace derivean::world
