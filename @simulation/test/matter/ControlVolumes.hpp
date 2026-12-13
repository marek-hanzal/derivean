#pragma once

#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter/fn/CommitMatter.hpp"
#include <algorithm>
#include <array>

namespace derivean::simulation::test {
inline constexpr double controlVoxelEdgeMeters = 0.125;
inline constexpr world::SpaceBox controlVoxel{{0, 0, 0},
                                              {controlVoxelEdgeMeters, controlVoxelEdgeMeters, controlVoxelEdgeMeters}};
inline constexpr world::SpaceBox unitCube{{0, 0, 0}, {1, 1, 1}};
inline constexpr world::SpatialLayout controlLayout{{{-1, -1, -1}, {3, 2, 2}}, 0.5, 50000};
using ControlPoints = std::vector<world::MaterialPointInput>;

// Six monotone corner paths tile the box, with matching diagonals on shared walls.
template <typename Lower, typename Upper, typename Assign>
void appendLayer(ControlPoints& points, double left, double width, Lower lower, Upper upper, Assign assign) {
    std::array<unsigned, 3> order{1, 2, 4};
    const auto corner = [&](unsigned mask) {
        const double horizontal = left + ((mask & 1U) ? width : 0);
        return world::Vector3Double{horizontal, (mask & 2U) ? 1.0 : 0.0,
                                    (mask & 4U) ? upper(horizontal) : lower(horizontal)};
    };
    do {
        const world::MaterialVolume extent{{corner(0), corner(order[0]), corner(order[0] + order[1]), corner(7)}};
        points.push_back(assign(extent));
    } while (std::next_permutation(order.begin(), order.end()));
}

inline ControlPoints separatedLayers(bool filled = false) {
    ControlPoints points;
    const auto layer = [&](double bottom, double top, double energy, double verticalMomentum) {
        appendLayer(
            points, 0, 1,
            [=](double) {
                return bottom;
            },
            [=](double) {
                return top;
            },
            [=](world::MaterialVolume extent) {
                return world::MaterialPointInput{extent, {{0, 100}, {1, 25}}, energy / 6, {0, 0, verticalMomentum / 6}};
            });
    };
    layer(0, filled ? 0.5 : 0.25, 2000000, -1500);
    layer(filled ? 0.5 : 0.75, 1, 3000000, 1500);
    return points;
}

inline ControlPoints inclinedLayer() {
    ControlPoints points;
    const auto bottom = [](double horizontal) {
        return 0.1 + 0.25 * horizontal;
    };
    const auto top = [=](double horizontal) {
        return bottom(horizontal) + 0.05;
    };
    const auto material = [](std::uint32_t component) {
        return [=](world::MaterialVolume extent) {
            return world::MaterialPointInput{
                extent, {{component, 1000 * world::materialVolumeCubicMeters(extent)}}, 0, {}};
        };
    };
    for (double left : {0.0, 1.0}) {
        appendLayer(
            points, left, 1,
            [](double) {
                return 0.0;
            },
            bottom, material(0));
        appendLayer(points, left, 1, bottom, top, material(1));
        appendLayer(
            points, left, 1, top,
            [](double) {
                return 1.0;
            },
            material(0));
    }
    return points;
}

inline world::SectionPlane frontSection(double width, double depth) {
    return {{0, depth, 0}, {width, 0, 0}, {0, 0, 1}, false};
}

inline double componentArea(const world::SectionReading& reading, std::uint32_t component) {
    double area = 0;
    for (const auto& patch : reading.patches) {
        const auto mixture = world::pointComponents(*reading.fields, patch.point);
        if (mixture.size() == 1 && mixture.front().component == component) {
            area += patch.areaSquareMeters;
        }
    }
    return area;
}
} // namespace derivean::simulation::test
