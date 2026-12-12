#include "world-voxel/fn/IntersectCube.hpp"

#include "world-volume/fn/Coordinates.hpp"
#include "world-voxel/fn/Measure.hpp"

namespace derivean::world {
namespace {

bool validCube(const MetricCube& cube) {
    if (!(cube.edgeMeters > 0.) || !std::isfinite(computeVectorLengthSquared(cube.centerMeters))) {
        return false;
    }
    for (unsigned first = 0; first < 3; ++first) {
        for (unsigned second = 0; second <= first; ++second) {
            const double expected = first == second ? 1. : 0.;
            if (!(std::abs(computeDotProduct(cube.axes[first], cube.axes[second]) - expected) <= projectionRoundoff)) {
                return false;
            }
        }
    }
    return true;
}

// The enclosing Cartesian intervals bound each projective coordinate.
// A panel cannot own any point with scale below the central half-width.
std::optional<VolumeBounds> candidateBounds(const WorldGrid& grid, const MetricCube& cube, std::uint32_t block) {
    const auto axes = frameAxes(block);
    const bool cartesian = block == centerBlock;
    const double center = projectAxis(cube.centerMeters, axes[2]);
    const double reach = intersection::extent(cube, axes[2]);
    const double low = cartesian ? grid.centerHalfWidthMeters : std::max(grid.centerHalfWidthMeters, center - reach);
    const double high = cartesian ? grid.centerHalfWidthMeters : center + reach;
    if (high < low) {
        return {};
    }
    VolumeBounds bounds;
    for (unsigned axis = 0; axis < (cartesian ? 3u : 2u); ++axis) {
        const double value = projectAxis(cube.centerMeters, axes[axis]);
        const double span = intersection::extent(cube, axes[axis]);
        if (value - span > high || value + span < -high) {
            return {};
        }
        const double lower = (value - span) / (value - span < 0. ? low : high);
        const double upper = (value + span) / (value + span < 0. ? high : low);
        const double padding = projectionRoundoff * grid.panelWidth;
        bounds.lower[axis] = std::max(0., angularIndex(lower, grid.panelWidth) - padding);
        bounds.upper[axis] =
            std::min(static_cast<double>(grid.panelWidth), angularIndex(upper, grid.panelWidth) + padding);
    }
    if (!cartesian) {
        const double radius = computeVectorLength(cube.centerMeters);
        const double radiusSpan = std::sqrt(3.) * 0.5 * cube.edgeMeters;
        const double inner = std::max(grid.centerHalfWidthMeters, radius - radiusSpan);
        const double outer = radius + radiusSpan;
        const auto count = intervalCount(grid, block, 2);
        // Cap membership is monotone in both scale and radius. Retain ties here,
        // then test the finite volume independently of point ownership.
        const auto findCut = [&](double scale, double length, double threshold) {
            std::uint32_t left = 0, right = count + 1;
            while (left < right) {
                const auto middle = left + (right - left) / 2;
                const auto [plane, sphere] = radialCoefficients(grid, middle);
                if (plane / scale + sphere / length < threshold) {
                    left = middle + 1;
                } else {
                    right = middle;
                }
            }
            return left;
        };
        const auto first = findCut(low, inner, 1. - projectionRoundoff);
        bounds.lower[2] = first ? first - 1 : 0;
        bounds.upper[2] = std::min(count, findCut(high, outer, 1. + projectionRoundoff));
    }
    return bounds;
}

bool visit(const WorldGrid& grid, const VolumePartition& partition, const MetricCube& cube,
           const VolumeAddress& address, const VolumeBounds& candidates, double roundoff, VoxelIntersection& result) {
    const auto region = volumeBounds(address);
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (region.upper[axis] < candidates.lower[axis] || region.lower[axis] > candidates.upper[axis]) {
            return true;
        }
    }
    if (const auto split = partition.find(address); split != partition.end()) {
        const auto children = split->second == Division::Horizontal ? 4u : 2u;
        for (unsigned child = 0; child < children; ++child) {
            if (!visit(grid, partition, cube, childVolume(address, split->second, child), candidates, roundoff,
                       result)) {
                return false;
            }
        }
        return true;
    }
    const auto bounds = metricBounds(grid, address.block, region);
    const double volume = address.block == centerBlock ? intersection::cartesianVolume(cube, bounds)
                                                       : intersection::panelVolume(grid, cube, address.block, bounds);
    if (!std::isfinite(volume) || volume < -roundoff) {
        return false;
    }
    if (volume > roundoff) {
        result.parts.push_back({address, volume});
    }
    return true;
}

bool visitRoots(const WorldGrid& grid, const MetricCube& cube, const auto& visitor) {
    for (std::uint32_t block = 0; block <= centerBlock; ++block) {
        const auto bounds = candidateBounds(grid, cube, block);
        if (!bounds) {
            continue;
        }
        const auto start = [&](unsigned axis) {
            return static_cast<std::uint32_t>(bounds->lower[axis]);
        };
        for (auto first = start(0); first < bounds->upper[0]; ++first) {
            for (auto second = start(1); second < bounds->upper[1]; ++second) {
                for (auto third = start(2); third < bounds->upper[2]; ++third) {
                    if (!visitor(VolumeAddress{block, {first, second, third}}, *bounds)) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

} // namespace

std::vector<VolumeAddress> candidateRoots(const WorldGrid& grid, const MetricCube& cube) {
    std::vector<VolumeAddress> roots;
    if (validCube(cube) && std::sqrt(3.) * cube.edgeMeters < grid.centerHalfWidthMeters && grid.panelWidth &&
        grid.sphericalRadiiMeters.size() >= 2) {
        visitRoots(grid, cube, [&](VolumeAddress address, const VolumeBounds&) {
            roots.push_back(address);
            return true;
        });
    }
    return roots;
}

std::optional<VoxelIntersection> intersectCube(const WorldGrid& grid, const VolumePartition& partition,
                                               const MetricCube& cube) {
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    if (!validCube(cube) || !std::isnormal(volume) || !(std::sqrt(3.) * cube.edgeMeters < grid.centerHalfWidthMeters) ||
        !grid.panelWidth || grid.sphericalRadiiMeters.size() < 2) {
        return {};
    }
    VoxelIntersection result;
    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    const double outside = intersection::exteriorVolume(grid, cube);
    if (!std::isfinite(outside) || outside < -roundoff) {
        return {};
    }
    if (outside > roundoff) {
        result.outsideCubicMeters = outside;
    }
    if (!visitRoots(grid, cube, [&](VolumeAddress address, const VolumeBounds& bounds) {
            return visit(grid, partition, cube, address, bounds, roundoff, result);
        })) {
        return {};
    }
    std::ranges::sort(result.parts, {}, &VoxelPart::address);
    double sum = result.outsideCubicMeters;
    for (const auto& part : result.parts) {
        sum += part.volumeCubicMeters;
    }
    result.closureErrorCubicMeters = sum - volume;
    if (!(std::abs(result.closureErrorCubicMeters) <= volume * 1.e-9)) {
        return {};
    }
    return result;
}

} // namespace derivean::world
