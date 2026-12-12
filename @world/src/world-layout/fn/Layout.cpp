#include "world-layout/fn/Layout.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

namespace derivean::world {
namespace {

bool validFill(const MaterialFill& fill, const MaterialView& view) {
    if (fill.poreHost && (fill.ordinals.empty() || *fill.poreHost >= view.portions.size() ||
                          std::ranges::find(fill.ordinals, *fill.poreHost) != fill.ordinals.end())) {
        return false;
    }
    for (std::size_t index = 0; index < fill.ordinals.size(); ++index) {
        if (fill.ordinals[index] >= view.portions.size() ||
            (index && fill.ordinals[index - 1] >= fill.ordinals[index])) {
            return false;
        }
    }
    return view.state != MaterialState::Mixture || fill.ordinals.empty() ||
           fill.ordinals.size() == view.portions.size();
}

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

double containedVolume(const WorldGrid& grid, const VolumeAddress& root, const MaterialLayout& layout,
                       const MaterialPatch& patch) {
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
    const auto result = intersectCube(grid, {}, cube);
    if (!result || std::ranges::find(result->parts, root, &VoxelPart::address) == result->parts.end()) {
        return 0.;
    }
    auto window = intersection::cellWindow(grid, cube, root);
    for (unsigned axis = 0; axis < 3; ++axis) {
        intersection::restrictWindow(
            window, {scaleVector(layout.axes[axis], -1.), center[axis] - patch.boundsMeters.lower[axis]});
        intersection::restrictWindow(window, {layout.axes[axis], patch.boundsMeters.upper[axis] - center[axis]});
    }
    return intersection::windowVolume(window, cube);
}

} // namespace

bool assignLayout(MaterialInventory& inventory, VolumeAddress root, MaterialLayout layout) {
    const auto view = materialAt(inventory, root);
    if (view.state == MaterialState::Unavailable || root != view.owner || layout.patches.empty() ||
        !validFill(layout.background, view) || inventory.layouts.contains(root) || !placeWalls(layout)) {
        return false;
    }
    layout.supportCubicMeters.assign(view.portions.size(), 0.);
    double total = 0., correction = 0.;
    for (std::size_t index = 0; index < layout.patches.size(); ++index) {
        auto& patch = layout.patches[index];
        if (!validFill(patch.fill, view)) {
            return false;
        }
        for (std::size_t other = 0; other < index; ++other) {
            if (overlap(patch.boundsMeters, layout.patches[other].boundsMeters)) {
                return false;
            }
        }
        const double volume = containedVolume(*inventory.grid, root, layout, patch);
        if (!(volume > 0.)) {
            return false;
        }
        patch.occupiedCubicMeters = volume;
        for (auto ordinal : patch.fill.ordinals) {
            layout.supportCubicMeters[ordinal] += volume;
        }
        const double corrected = volume - correction;
        const double sum = total + corrected;
        correction = (sum - total) - corrected;
        total = sum;
    }
    const double available = volumeCubicMeters(*inventory.grid, root);
    if (total > available * (1. + 1.e-9)) {
        return false;
    }
    for (auto ordinal : layout.background.ordinals) {
        layout.supportCubicMeters[ordinal] += std::max(0., available - total);
    }
    for (double volume : layout.supportCubicMeters) {
        if (!(volume > 0.)) {
            return false;
        }
    }
    inventory.layouts.emplace(root, std::move(layout));
    return true;
}

MaterialRegion regionOf(const MaterialView& view, const MaterialFill* fill) {
    MaterialRegion region;
    if (fill) {
        region.state = fill->ordinals.empty()       ? MaterialState::Empty
                       : fill->ordinals.size() == 1 ? MaterialState::Single
                                                    : MaterialState::Mixture;
        for (auto ordinal : fill->ordinals) {
            region.owners.push_back({view.owner, ordinal});
        }
        if (fill->poreHost) {
            region.poreHost = PortionAddress{view.owner, *fill->poreHost};
        }
    } else {
        region.state = view.state;
        if (view.state == MaterialState::Separate) {
            region.unlocatedStock = view.owner;
        }
        if (view.state == MaterialState::Single || view.state == MaterialState::Mixture) {
            for (std::size_t index = 0; index < view.portions.size(); ++index) {
                region.owners.push_back({view.owner, index});
            }
        }
    }
    return region;
}

std::array<double, 3> framePosition(const MaterialLayout& layout, Vector3Double positionMeters) {
    const auto offset = subtractVectors(positionMeters, layout.originMeters);
    return {computeDotProduct(offset, layout.axes[0]), computeDotProduct(offset, layout.axes[1]),
            computeDotProduct(offset, layout.axes[2])};
}

MaterialRegion materialAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters) {
    if (!inventory.grid) {
        return {};
    }
    const double radius = computeVectorLength(positionMeters);
    if (!std::isfinite(radius) || radius > inventory.grid->outerRadiusMeters) {
        return {};
    }
    auto sample = sampleVolume(*inventory.grid, {}, radius == 0. ? Vector3Double{1., 0., 0.} : positionMeters,
                               inventory.grid->planetRadiusMeters - radius);
    if (!sample) {
        return {};
    }
    const auto view = materialAt(inventory, sample->address);
    const auto found = inventory.layouts.find(view.owner);
    if (found == inventory.layouts.end()) {
        return regionOf(view, nullptr);
    }
    const auto& layout = found->second;
    const auto local = framePosition(layout, positionMeters);
    for (const auto& patch : layout.patches) {
        bool inside = true;
        for (unsigned axis = 0; axis < 3; ++axis) {
            inside &= local[axis] >= patch.boundsMeters.lower[axis] && local[axis] < patch.boundsMeters.upper[axis];
        }
        if (inside) {
            return regionOf(view, &patch.fill);
        }
    }
    return regionOf(view, &layout.background);
}

} // namespace derivean::world
