#include "world-contact/fn/SurfaceIntegral.hpp"
#include "world-cut/fn/SphericalWindow.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-voxel/fn/CapIntegral.hpp"

namespace derivean::world::intersection {

void restrictWindow(ContactWindow& window, CutPlane plane) {
    for (auto& previous : window.planes) {
        if (computeVectorLengthSquared(subtractVectors(previous.normal, plane.normal)) <=
            projectionRoundoff * projectionRoundoff) {
            previous.distanceMeters = std::min(previous.distanceMeters, plane.distanceMeters);
            return;
        }
    }
    window.planes.push_back(plane);
}

CutPlane cellPlane(const WorldGrid& grid, const MetricCube& cube, VolumeAddress root, unsigned side) {
    const auto bounds = metricBounds(grid, root.block, volumeBounds(root));
    const auto axis = side / 2;
    const auto sign = side % 2 ? 1. : -1.;
    const double position = side % 2 ? bounds.upper[axis] : bounds.lower[axis];
    const auto axes = frameAxes(root.block);
    const double center = projectAxis(cube.centerMeters, axes[axis]);
    std::array<double, 3> components{};
    components[axis] = sign;
    double distance;
    if (root.block == centerBlock || axis == 2) {
        distance = sign * ((root.block == centerBlock ? position : grid.centerHalfWidthMeters) - center);
    } else {
        components[2] = -position * sign;
        distance = sign * std::fma(position, projectAxis(cube.centerMeters, axes[2]), -center);
    }
    const auto normal = orientVector(root.block, components[0], components[1], components[2]);
    const double length = computeVectorLength(normal);
    return {scaleVector(normal, 1. / length), distance / length};
}

ContactWindow cellWindow(const WorldGrid& grid, const MetricCube& cube, VolumeAddress root) {
    ContactWindow window;
    window.planes.reserve(18);
    for (auto axis : cube.axes) {
        for (double sign : {-1., 1.}) {
            restrictWindow(window, {scaleVector(axis, sign), cube.edgeMeters * 0.5});
        }
    }
    const bool central = root.block == centerBlock;
    for (unsigned side = 0; side < (central ? 6u : 4u); ++side) {
        restrictWindow(window, cellPlane(grid, cube, root, side));
    }
    if (!central) {
        const auto axis = frameAxes(root.block)[2];
        const double lower = root.root[2];
        window.lower = radialCut(grid, cube, axis, lower);
        window.upper = radialCut(grid, cube, axis, lower + 1.);
        if (lower == 0.) {
            restrictWindow(window, cellPlane(grid, cube, root, 4));
        }
    }
    return window;
}

// Start in the requested plane with a square larger than the probe circumsphere.
FacePolygon section(const ContactWindow& window, const MetricCube& cube, CutPlane wall) {
    if (std::abs(wall.distanceMeters) > cube.edgeMeters) {
        return {};
    }
    const Vector3Double seed =
        std::abs(wall.normal.coordinateX) < 0.8 ? Vector3Double{1, 0, 0} : Vector3Double{0, 1, 0};
    const auto first = normalizeVector(computeCrossProduct(wall.normal, seed));
    const auto second = computeCrossProduct(wall.normal, first);
    auto face = rectangle(scaleVector(wall.normal, wall.distanceMeters), scaleVector(first, cube.edgeMeters),
                          scaleVector(second, cube.edgeMeters));
    for (auto plane : window.planes) {
        // On this face w·point equals the wall distance. Subtract that
        // equality before projection whenever it shortens the unit normal
        // (|n ± w|² = 2 ± 2 n·w). This retains small clearances between
        // nearly parallel walls. See Goldberg in docs/credits.md.
        const double alignment = computeDotProduct(plane.normal, wall.normal);
        if (std::abs(alignment) > .5) {
            const double orientation = std::copysign(1., alignment);
            plane.distanceMeters -= orientation * wall.distanceMeters;
            if (computeVectorLengthSquared(computeCrossProduct(plane.normal, wall.normal)) <=
                projectionRoundoff * projectionRoundoff) {
                if (plane.distanceMeters < 0.) {
                    return {};
                }
                continue;
            }
            plane.normal = subtractVectors(plane.normal, scaleVector(wall.normal, orientation));
        }
        clip(face, [&](Vector3Double point) {
            return plane.distanceMeters - computeDotProduct(plane.normal, point);
        });
        if (face.count < 3) {
            return {};
        }
    }
    return face;
}

namespace {
// A face, edge or point lies on at least one active plane throughout. Test the
// span along every plane normal instead of treating all small volumes as empty.
// A small spherical remnant can sit inside a full-dimensional clipping window.
bool hasInterior(const ContactWindow& window, const MetricCube& cube) {
    std::vector<double> clearance(window.planes.size());
    for (const auto& wall : window.planes) {
        const auto polygon = section(window, cube, wall);
        for (std::size_t vertex = 0; vertex < polygon.count; ++vertex) {
            for (std::size_t index = 0; index < window.planes.size(); ++index) {
                const auto& plane = window.planes[index];
                const double distance =
                    plane.distanceMeters - computeDotProduct(plane.normal, vertexAt(polygon, vertex));
                clearance[index] = std::max(clearance[index], distance);
            }
        }
    }
    return std::ranges::min(clearance) > projectionRoundoff * cube.edgeMeters;
}
} // namespace

double windowVolume(const ContactWindow& window, const MetricCube& cube) {
    // A flat window still has a contact area, but it has no three-dimensional interior.
    for (std::size_t first = 0; first < window.planes.size(); ++first) {
        const auto& wall = window.planes[first];
        for (std::size_t second = first + 1; second < window.planes.size(); ++second) {
            const auto& other = window.planes[second];
            if (wall.distanceMeters <= -other.distanceMeters &&
                computeVectorLengthSquared(addVectors(wall.normal, other.normal)) == 0.) {
                return 0.;
            }
        }
    }
    if (!window.cuts.empty()) {
        return clippedMeasure(window, cube, nullptr);
    }
    double volume = 0.;
    const double tolerance = 1.e-13 * cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    for (const auto& wall : window.planes) {
        const auto face = section(window, cube, wall);
        if (!face.count) {
            continue;
        }
        if (!window.lower) {
            volume += wall.distanceMeters * integrateFace(face, triangleArea) / 3.;
            continue;
        }
        // Angular planes are parallel to the radial primitive and carry no flux.
        const double distance = computeDotProduct(wall.normal, cube.centerMeters) + wall.distanceMeters;
        // A thin remnant below the upper wall would be lost by subtracting
        // two almost full volumes. Integrate on its own side of that wall.
        const bool lowerActive = window.lower->sphereMeters > 0. || window.lower->planeMeters > 0.;
        if ((window.upper && !lowerActive) || (!window.upper && window.lower->sphereMeters > 0.)) {
            const auto& cut = lowerActive ? *window.lower : *window.upper;
            const auto flux = [&](Vector3Double point) {
                const double ratio = levelValue(cut, point);
                return SurfaceMeasure{distance * ratio * (1. - ratio + ratio * ratio / 3.), {}};
            };
            volume += integrateCapSide(face, cut, cube.edgeMeters, flux, lowerActive ? 1. : -1.).area;
        } else {
            volume += capIntegral(face, *window.lower, distance, tolerance);
            if (window.upper) {
                volume -= capIntegral(face, *window.upper, distance, tolerance);
            }
        }
    }
    // A vertex tangent to a radial cut can integrate to a fragment with
    // less than one resolvable coordinate interval along all three axes.
    const double resolution = projectionRoundoff * cube.edgeMeters;
    if (std::abs(volume) <= resolution * resolution * resolution ||
        (std::abs(volume) <= tolerance && !hasInterior(window, cube))) {
        return 0.;
    }
    return volume;
}
} // namespace derivean::world::intersection
