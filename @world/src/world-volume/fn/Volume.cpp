#include "world-volume/fn/Coordinates.hpp"

#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Quadrature.hpp"
#include "world-volume/fn/SectorVolume.hpp"
#include <algorithm>

namespace derivean::world {

bool validAddress(const WorldGrid& grid, const VolumeAddress& address) noexcept {
    if (address.block > centerBlock || address.horizontalLevel > maximumRefinements ||
        address.depthLevel > maximumRefinements || grid.sphericalRadiiMeters.size() < 2) {
        return false;
    }
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (address.root[axis] >= intervalCount(grid, address.block, axis) ||
            address.offset[axis] >= (1u << levelAlong(address, axis))) {
            return false;
        }
    }
    return true;
}

bool validPartition(const WorldGrid& grid, const VolumePartition& partition) {
    VolumePartition constructed;
    std::vector<VolumeAddress> nodes;
    for (const auto& [node, division] : partition) {
        nodes.push_back(node);
    }
    std::ranges::sort(nodes, {}, [](const auto& node) {
        return node.depthLevel + node.horizontalLevel;
    });
    for (const auto& node : nodes) {
        if (!splitVolume(grid, constructed, node, partition.at(node))) {
            return false;
        }
    }
    return constructed == partition;
}

bool splitVolume(const WorldGrid& grid, VolumePartition& partition, const VolumeAddress& address, Division division) {
    if (!validAddress(grid, address) || !isLeaf(partition, address) ||
        (division == Division::Depth ? address.depthLevel : address.horizontalLevel) >= maximumRefinements) {
        return false;
    }
    return partition.emplace(address, division).second;
}

bool coarsenAtLeaf(const WorldGrid& grid, VolumePartition& partition, const VolumeAddress& leaf) {
    if (!validAddress(grid, leaf) || !validPartition(grid, partition) || !isLeaf(partition, leaf)) {
        return false;
    }
    // Levels alone cannot tell which axis was split last. Only one parent exists in this tree.
    for (const auto division : {Division::Horizontal, Division::Depth}) {
        auto parent = leaf;
        auto& level = division == Division::Depth ? parent.depthLevel : parent.horizontalLevel;
        if (level == 0) {
            continue;
        }
        --level;
        if (division == Division::Depth) {
            parent.offset[2] /= 2;
        } else {
            parent.offset[0] /= 2;
            parent.offset[1] /= 2;
        }
        const auto node = partition.find(parent);
        if (node == partition.end() || node->second != division) {
            continue;
        }
        const auto count = division == Division::Depth ? 2u : 4u;
        for (unsigned child = 0; child < count; ++child) {
            if (partition.contains(childVolume(parent, division, child))) {
                return false;
            }
        }
        partition.erase(node);
        return true;
    }
    return false;
}

double volumeCubicMeters(const WorldGrid& grid, const VolumeAddress& address) {
    if (!validAddress(grid, address)) {
        return 0.;
    }
    // With no horizontal cuts, a spherical sector already has its exact angular area.
    // Avoid projecting the same four panel edges again at every depth.
    if (address.block != centerBlock && address.horizontalLevel == 0 && address.root[2] >= grid.transitionIntervals) {
        const auto index = surfaceIndex(grid.panelWidth, address.block, address.root[0], address.root[1]);
        const double solidAngle =
            grid.cellAreasSquareMeters[index] / (grid.planetRadiusMeters * grid.planetRadiusMeters);
        const auto radial = address.root[2] - grid.transitionIntervals;
        if (address.depthLevel == 0) {
            return sectorVolumeCubicMeters(solidAngle, grid.sphericalRadiiMeters[radial],
                                           grid.sphericalRadiiMeters[radial + 1]);
        }
        const auto cuts = volumeBounds(address);
        return integratedVolumeCubicMeters(solidAngle, radialCoefficients(grid, cuts.lower[2])[1],
                                           radialCoefficients(grid, cuts.upper[2])[1], scaleThickness(grid, cuts, 1.));
    }
    const auto bounds = metricBounds(grid, address.block, volumeBounds(address));
    if (address.block == centerBlock) {
        double volume = 1.;
        for (unsigned axis = 0; axis < 3; ++axis) {
            volume *= bounds.upper[axis] - bounds.lower[axis];
        }
        return volume;
    }
    const auto [innerPlane, innerSphere] = radialCoefficients(grid, bounds.lower[2]);
    const auto [outerPlane, outerSphere] = radialCoefficients(grid, bounds.upper[2]);
    // The Jacobian of (across,up,scale) -> scale*(across,up,1) is scale squared.
    double volume = 0.;
    integratePanel(bounds, [&](double across, double up, double weight) {
        const double rayLength = std::sqrt(1. + across * across + up * up);
        volume +=
            integratedVolumeCubicMeters(weight, innerPlane + innerSphere / rayLength,
                                        outerPlane + outerSphere / rayLength, scaleThickness(grid, bounds, rayLength));
    });
    return volume;
}

namespace {

double radiusOnRay(const WorldGrid& grid, double index, double rayLength) {
    const auto [plane, sphere] = radialCoefficients(grid, index);
    return plane * rayLength + sphere;
}

std::array<double, 2> rayExtent(const WorldGrid& grid, const VolumeAddress& address, Vector3Double direction,
                                double rayLength) {
    const auto bounds = metricBounds(grid, address.block, volumeBounds(address));
    if (address.block != centerBlock) {
        return {radiusOnRay(grid, bounds.lower[2], rayLength), radiusOnRay(grid, bounds.upper[2], rayLength)};
    }
    double inner = 0., outer = grid.outerRadiusMeters;
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double component = projectAxis(direction, static_cast<int>(axis + 1));
        if (component == 0.) {
            continue;
        }
        const double lower = bounds.lower[axis] / component;
        const double upper = bounds.upper[axis] / component;
        inner = std::max(inner, std::min(lower, upper));
        outer = std::min(outer, std::max(lower, upper));
    }
    return {inner, outer};
}

double radialIndex(const WorldGrid& grid, double radius, double rayLength) {
    const auto& radii = grid.sphericalRadiiMeters;
    // Compare the distance in metres. Dividing by the local spacing first
    // can round the same spherical cut to different sides on different rays.
    const auto resolveRadialCut = [&](double index) {
        const double cut = nearestCut(index);
        const double distance = radiusOnRay(grid, cut, rayLength) - radius;
        return std::abs(distance) <= projectionRoundoff * grid.outerRadiusMeters ? cut : index;
    };
    if (radius < radii.front()) {
        const double cubeRadius = grid.centerHalfWidthMeters * rayLength;
        const double spacing = (radii.front() - cubeRadius) / grid.transitionIntervals;
        return resolveRadialCut((radius - cubeRadius) / spacing);
    }
    const auto upper = std::upper_bound(radii.begin(), radii.end(), radius);
    if (upper == radii.end()) {
        return intervalCount(grid, 0, 2);
    }
    const auto lower = upper - 1;
    const double spacing = *upper - *lower;
    return resolveRadialCut(grid.transitionIntervals + (lower - radii.begin()) + (radius - *lower) / spacing);
}

} // namespace

std::optional<VolumeSample> sampleVolume(const WorldGrid& grid, const VolumePartition& partition,
                                         Vector3Double direction, double depthMeters) {
    if (!std::isfinite(depthMeters) || depthMeters > grid.planetRadiusMeters ||
        depthMeters < grid.planetRadiusMeters - grid.outerRadiusMeters ||
        locateSurfaceCell(grid, direction) == grid.totalCellCount) {
        return {};
    }
    const double radius = grid.planetRadiusMeters - depthMeters;
    const auto panel = dominantPanel(direction);
    const auto axes = frameAxes(panel);
    const double maximum = projectAxis(direction, axes[2]);
    const Vector3Double ray{direction.coordinateX / maximum, direction.coordinateY / maximum,
                            direction.coordinateZ / maximum};
    const double rayLength = computeVectorLength(ray);
    const auto unit = scaleVector(ray, 1. / rayLength);
    const double cubeRadius = grid.centerHalfWidthMeters * rayLength;
    VolumeAddress root;
    std::array<double, 3> coordinates{};
    if (cubeRadius - radius > projectionRoundoff * grid.outerRadiusMeters) {
        root.block = centerBlock;
        for (unsigned axis = 0; axis < 3; ++axis) {
            coordinates[axis] = angularIndex(
                projectAxis(unit, static_cast<int>(axis + 1)) * radius / grid.centerHalfWidthMeters, grid.panelWidth);
        }
    } else {
        root.block = panel;
        for (unsigned axis = 0; axis < 2; ++axis) {
            coordinates[axis] = angularIndex(projectAxis(ray, axes[axis]), grid.panelWidth);
        }
        coordinates[2] = radialIndex(grid, std::max(radius, cubeRadius), rayLength);
    }
    for (unsigned axis = 0; axis < 3; ++axis) {
        root.root[axis] =
            std::min(static_cast<std::uint32_t>(coordinates[axis]), intervalCount(grid, root.block, axis) - 1);
        coordinates[axis] -= root.root[axis];
    }
    const auto address = locateLeaf(partition, root, coordinates);
    const auto [inner, outer] = rayExtent(grid, address, unit, rayLength);
    return VolumeSample{address, volumeCubicMeters(grid, address), inner, outer};
}

std::vector<double> sampleVolumeSlice(const WorldGrid& grid, double depthMeters, const VolumePartition& partition) {
    std::vector<double> values;
    values.reserve(grid.totalCellCount);
    for (const auto direction : grid.cellDirections) {
        const auto sample = sampleVolume(grid, partition, direction, depthMeters);
        if (!sample) {
            return {};
        }
        values.push_back(sample->volumeCubicMeters);
    }
    return values;
}

} // namespace derivean::world
