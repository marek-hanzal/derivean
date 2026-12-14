#pragma once
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test::gravityScaling {
enum class Shape { cube, steppedSphere };
inline constexpr double halfWidthMeters = 864'000;

inline double cellWidthMeters(unsigned cellsPerAxis) {
    if (cellsPerAxis < 2 || cellsPerAxis > 100) {
        throw std::invalid_argument("Gravity scaling study requires 2 to 100 cells per axis");
    }
    return 2 * halfWidthMeters / cellsPerAxis;
}

inline world::SpatialLayout scalingLayout(unsigned cellsPerAxis) {
    const double widthMeters = cellWidthMeters(cellsPerAxis);
    constexpr double limitMeters = 10 * halfWidthMeters;
    return {{{-limitMeters, -limitMeters, -limitMeters}, {limitMeters, limitMeters, limitMeters}},
            widthMeters,
            64ULL * 6 * cellsPerAxis * cellsPerAxis * cellsPerAxis};
}

// Use the same lattice expression on both sides of every face, including nonintegral widths.
// Each ordering of local coordinates fills one sixth of the cube. Keep positive orientation.
inline void appendCell(std::vector<world::MaterialPointInput>& points, std::array<unsigned, 3> cell, double widthMeters,
                       double densityKilogramsPerCubicMeter) {
    const auto corner = [&](unsigned mask) {
        const auto coordinate = [&](unsigned axis) {
            return (cell[axis] + ((mask >> axis) & 1U)) * widthMeters - halfWidthMeters;
        };
        return world::Vector3Double{coordinate(0), coordinate(1), coordinate(2)};
    };
    std::array<unsigned, 3> order{1, 2, 4};
    do {
        world::MaterialVolume extent{{corner(0), corner(order[0]), corner(order[0] | order[1]), corner(7)}};
        auto& corners = extent.cornersMeters;
        const auto diagonal = [&](unsigned index) {
            return subtractVectors(corners[index], corners.front());
        };
        if (computeDotProduct(computeCrossProduct(diagonal(1), diagonal(2)), diagonal(3)) < 0) {
            std::swap(corners[1], corners[2]);
        }
        const double massKilograms = densityKilogramsPerCubicMeter * materialVolumeCubicMeters(extent);
        if (!std::isnormal(massKilograms) || massKilograms <= 0) {
            throw std::runtime_error("Invalid tetrahedron in gravity scaling study");
        }
        points.push_back({extent, {{7, massKilograms}}, 0, {}});
    } while (std::next_permutation(order.begin(), order.end()));
}

// Synthetic inventory only. A radial contrast and three unequal gradients break reflection symmetry.
inline std::vector<world::MaterialPointInput> scalingBody(unsigned cellsPerAxis, Shape shape = Shape::cube) {
    const double widthMeters = cellWidthMeters(cellsPerAxis);
    const auto centerFraction = [=](unsigned index) {
        return (2.0 * index + 1) / cellsPerAxis - 1;
    };
    std::vector<world::MaterialPointInput> points;
    points.reserve(6ULL * cellsPerAxis * cellsPerAxis * cellsPerAxis);
    for (unsigned first = 0; first < cellsPerAxis; ++first) {
        for (unsigned second = 0; second < cellsPerAxis; ++second) {
            for (unsigned third = 0; third < cellsPerAxis; ++third) {
                const world::Vector3Double center{centerFraction(first), centerFraction(second), centerFraction(third)};
                const double radiusSquared = computeVectorLengthSquared(center);
                if (shape == Shape::steppedSphere && radiusSquared > 1) {
                    continue;
                }
                const double densityKilogramsPerCubicMeter =
                    5400 - 720 * radiusSquared + computeDotProduct(center, {640, -320, 160});
                appendCell(points, {first, second, third}, widthMeters, densityKilogramsPerCubicMeter);
            }
        }
    }
    return points;
}
} // namespace derivean::simulation::test::gravityScaling
