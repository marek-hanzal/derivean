#include "world-layout/fn/PatchGeometry.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

namespace derivean::world {
bool validFill(const MaterialFill& fill, std::size_t count, MaterialState state) {
    if (fill.poreHost && (fill.ordinals.empty() || *fill.poreHost >= count ||
                          std::ranges::find(fill.ordinals, *fill.poreHost) != fill.ordinals.end())) {
        return false;
    }
    for (std::size_t index = 0; index < fill.ordinals.size(); ++index) {
        if (fill.ordinals[index] >= count || (index && fill.ordinals[index - 1] >= fill.ordinals[index])) {
            return false;
        }
    }
    return state != MaterialState::Mixture || fill.ordinals.empty() || fill.ordinals.size() == count;
}

namespace {
// Two evaluations of a common face can round to adjacent values. Resolve
// indistinguishable planes once, before testing overlaps or measuring stock.
bool placeWalls(MaterialLayout& layout) {
    for (unsigned axis = 0; axis < 3; ++axis) {
        std::vector<std::pair<double*, double>> walls;
        for (auto& patch : layout.patches) {
            const double center = projectAxis(patch.centerInFrameMeters, static_cast<int>(axis + 1));
            const double half = .5 * patch.edgeMeters;
            if (!(half > 0.) || !std::isfinite(std::abs(center) + half)) {
                return false;
            }
            const double uncertainty = std::numeric_limits<double>::epsilon() * (std::abs(center) + half);
            patch.boundsMeters.lower[axis] = center - half;
            patch.boundsMeters.upper[axis] = center + half;
            walls.emplace_back(&patch.boundsMeters.lower[axis], uncertainty);
            walls.emplace_back(&patch.boundsMeters.upper[axis], uncertainty);
        }
        std::ranges::sort(walls, {}, [](const auto& wall) {
            return std::pair{*wall.first, wall.second};
        });
        auto anchor = walls.front();
        for (const auto& wall : walls) {
            if (*wall.first - *anchor.first <= wall.second + anchor.second) {
                *wall.first = *anchor.first;
            } else {
                anchor = wall;
            }
        }
        for (const auto& patch : layout.patches) {
            if (patch.boundsMeters.lower[axis] >= patch.boundsMeters.upper[axis]) {
                return false;
            }
        }
    }
    return true;
}

bool overlap(const VolumeBounds& first, const VolumeBounds& second) {
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (first.lower[axis] >= second.upper[axis] || second.lower[axis] >= first.upper[axis]) {
            return false;
        }
    }
    return true;
}

} // namespace

bool preparePatches(MaterialLayout& layout, std::size_t count, MaterialState state) {
    if (layout.patches.empty() || !placeWalls(layout)) {
        return false;
    }
    layout.supportCubicMeters.assign(count, 0.);
    for (std::size_t index = 0; index < layout.patches.size(); ++index) {
        const auto& patch = layout.patches[index];
        if (!validFill(patch.fill, count, state)) {
            return false;
        }
        for (std::size_t other = 0; other < index; ++other) {
            if (overlap(patch.boundsMeters, layout.patches[other].boundsMeters)) {
                return false;
            }
        }
    }
    return true;
}

MetricCube enclosingCube(const MaterialLayout& layout, const MaterialPatch& patch) {
    MetricCube cube{layout.originMeters, layout.axes, patch.edgeMeters};
    for (int axis = 1; axis <= 3; ++axis) {
        cube.centerMeters = addVectors(
            cube.centerMeters, scaleVector(layout.axes[axis - 1], projectAxis(patch.centerInFrameMeters, axis)));
    }
    // The global centre is rounded to planetary coordinates. Enclose the original
    // patch, then impose its actual walls in the same local frame used by queries.
    const auto center = framePosition(layout, cube.centerMeters);
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double half =
            std::max(center[axis] - patch.boundsMeters.lower[axis], patch.boundsMeters.upper[axis] - center[axis]);
        cube.edgeMeters = std::max(cube.edgeMeters, 2. * half);
    }
    return cube;
}

std::array<double, 3> framePosition(const MaterialLayout& layout, Vector3Double positionMeters) {
    const auto offset = subtractVectors(positionMeters, layout.originMeters);
    return {computeDotProduct(offset, layout.axes[0]), computeDotProduct(offset, layout.axes[1]),
            computeDotProduct(offset, layout.axes[2])};
}

bool containsPoint(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double positionMeters) {
    const auto local = framePosition(layout, positionMeters);
    return containsLocalPoint(layout, patch, {local[0], local[1], local[2]});
}

bool containsLocalPoint(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double positionInFrameMeters) {
    const std::array local{positionInFrameMeters.coordinateX, positionInFrameMeters.coordinateY,
                           positionInFrameMeters.coordinateZ};
    for (unsigned axis = 0; axis < 3; ++axis) {
        // Half-open in a shared planet direction. Reversing the local axis
        // must not open a crack or give two owners to a common wall.
        const bool reversed = dominantPanel(layout.axes[axis]) % 2 != 0;
        const double lower = patch.boundsMeters.lower[axis];
        const double upper = patch.boundsMeters.upper[axis];
        if (local[axis] < lower || local[axis] > upper || local[axis] == (reversed ? lower : upper)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world
