#include "world-voxel/fn/Measure.hpp"

#include "world-volume/fn/Coordinates.hpp"
#include "world-voxel/fn/CapIntegral.hpp"
#include "world-voxel/fn/FacePolygonOperations.hpp"

namespace derivean::world::intersection {
namespace {

double sumFaces(const MetricCube& cube, const auto& flux) {
    double sum = 0.;
    for (unsigned axis = 0; axis < 3; ++axis) {
        for (double sign : {-1., 1.}) {
            auto face = cubeFace(cube, axis, sign);
            sum += flux(face, scaleVector(cube.axes[axis], sign));
        }
    }
    return sum;
}

double abovePlane(FacePolygon face, double height) {
    clip(face, [&](Vector3Double point) {
        return point.coordinateZ - height;
    });
    return integrateFace(face, [&](Vector3Double first, Vector3Double second, Vector3Double third) {
        return triangleArea(first, second, third) *
               ((first.coordinateZ - height) + (second.coordinateZ - height) + (third.coordinateZ - height)) / 3.;
    });
}

// See Ogita, Rump and Oishi (2005) in docs/credits.md.
// A tangential offset can vanish when |center| rounds to the dominant component.
// Recover |center|² - radius², including the low parts of the products and sums.
double squaredRadiusResidual(Vector3Double center, double radius) {
    double sum = -radius * radius;
    double error = -std::fma(radius, radius, sum);
    for (double component : {center.coordinateX, center.coordinateY, center.coordinateZ}) {
        const double square = component * component;
        error += std::fma(component, component, -square);
        const double next = sum + square;
        error += std::abs(sum) >= square ? (sum - next) + square : (square - next) + sum;
        sum = next;
    }
    return sum + error;
}

RadialCut curvedCut(const MetricCube& cube, double radius, double scale, double planeMeters, double sphereMeters,
                    int axis) {
    const double reach = std::sqrt(3.) * 0.5 * cube.edgeMeters;
    const auto curvature = [reach](double coefficient, double center) {
        const double minimum = center - reach;
        return coefficient == 0. ? 0. : coefficient / (minimum * minimum * minimum);
    };
    return {cube.centerMeters,
            radius,
            scale,
            planeMeters,
            sphereMeters,
            axis,
            squaredRadiusResidual(cube.centerMeters, radius),
            curvature(planeMeters, scale) + curvature(sphereMeters, radius)};
}

} // namespace

// A cap completely below the cube may use any radial primitive with divergence one.
// Anchor it near the voxel to avoid subtracting two planet-sized fluxes.
std::optional<RadialCut> radialCut(const WorldGrid& grid, const MetricCube& cube, int axis, double index,
                                   double displacementMeters) {
    auto [planeMeters, sphereMeters] = radialCoefficients(grid, index);
    sphereMeters += displacementMeters;
    const double scale = projectAxis(cube.centerMeters, axis);
    const double radius = computeVectorLength(cube.centerMeters);
    const double reach = std::sqrt(3.) * 0.5 * cube.edgeMeters;
    if (planeMeters / (scale + reach) + sphereMeters / (radius + reach) > 1. + projectionRoundoff) {
        return {};
    }
    if (scale > reach && planeMeters / (scale - reach) + sphereMeters / (radius - reach) < 1. - projectionRoundoff) {
        return RadialCut{cube.centerMeters, radius, scale, 0., 0., axis};
    }
    return curvedCut(cube, radius, scale, planeMeters, sphereMeters, axis);
}

namespace {
// Every point of the cube lies inside its circumsphere. Require that sphere
// to clear all four angular planes, including panel seams.
bool clearOfAngularWalls(const MetricCube& cube, const std::array<int, 3>& axes, const VolumeBounds& bounds) {
    const double scale = projectAxis(cube.centerMeters, axes[2]);
    const double reach = std::sqrt(3.) * 0.5 * cube.edgeMeters + projectionRoundoff * scale;
    for (unsigned axis = 0; axis < 2; ++axis) {
        const double center = projectAxis(cube.centerMeters, axes[axis]);
        const auto clearance = [&](double tangent) {
            return std::fma(-tangent, scale, center) / std::sqrt(1. + tangent * tangent);
        };
        if (clearance(bounds.lower[axis]) <= reach || clearance(bounds.upper[axis]) >= -reach) {
            return false;
        }
    }
    return true;
}

double faceTolerance(const MetricCube& cube) {
    return cube.edgeMeters * cube.edgeMeters * cube.edgeMeters * 1.e-13;
}

} // namespace

// The vertical primitive clamped to the Cartesian interval has divergence
// one inside, zero outside. Only the two lateral pairs need polygon clipping.
double cartesianVolume(const MetricCube& cube, const VolumeBounds& bounds) {
    const double reach = extent(cube, 3);
    const double lower = std::max(-reach, bounds.lower[2] - cube.centerMeters.coordinateZ);
    const double upper = std::min(reach, bounds.upper[2] - cube.centerMeters.coordinateZ);
    if (lower >= upper) {
        return 0.;
    }
    return sumFaces(cube, [&](FacePolygon& face, Vector3Double normal) {
        if (normal.coordinateZ == 0.) {
            return 0.;
        }
        for (unsigned axis = 0; axis < 2; ++axis) {
            const int direction = static_cast<int>(axis + 1);
            const double center = projectAxis(cube.centerMeters, direction);
            clip(face, [&](Vector3Double point) {
                return center - bounds.lower[axis] + projectAxis(point, direction);
            });
            clip(face, [&](Vector3Double point) {
                return bounds.upper[axis] - center - projectAxis(point, direction);
            });
        }
        return normal.coordinateZ * (abovePlane(face, lower) - abovePlane(face, upper));
    });
}

double panelVolume(const WorldGrid& grid, const MetricCube& cube, std::uint32_t block, const VolumeBounds& bounds) {
    const auto axes = frameAxes(block);
    const auto lower = radialCut(grid, cube, axes[2], bounds.lower[2]);
    if (!lower) {
        return 0.;
    }
    const auto upper = radialCut(grid, cube, axes[2], bounds.upper[2]);
    if (upper && upper->sphereMeters == 0. && upper->planeMeters == 0.) {
        return 0.;
    }
    if (!upper && lower->sphereMeters == 0. && lower->planeMeters == 0. && clearOfAngularWalls(cube, axes, bounds)) {
        return cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    }
    const double tolerance = faceTolerance(cube);
    return sumFaces(cube, [&](FacePolygon& face, Vector3Double normal) {
        // Below the innermost cap every untruncated contribution is zero.
        if (lower->planeMeters != 0. || lower->sphereMeters != 0.) {
            clip(face, [&](Vector3Double point) {
                return lower->centerScaleMeters - grid.centerHalfWidthMeters + projectAxis(point, axes[2]);
            });
        }
        for (unsigned axis = 0; axis < 2; ++axis) {
            const double center = projectAxis(cube.centerMeters, axes[axis]);
            const auto trim = [&](double tangent, double sign) {
                const double base = std::fma(-tangent, lower->centerScaleMeters, center);
                clip(face, [&](Vector3Double point) {
                    return sign *
                           (base + std::fma(-tangent, projectAxis(point, axes[2]), projectAxis(point, axes[axis])));
                });
            };
            trim(bounds.lower[axis], 1.);
            trim(bounds.upper[axis], -1.);
        }
        const double distance = computeDotProduct(normal, cube.centerMeters) + 0.5 * cube.edgeMeters;
        return capIntegral(face, *lower, distance, tolerance) -
               (upper ? capIntegral(face, *upper, distance, tolerance) : 0.);
    });
}

double exteriorVolume(const WorldGrid& grid, const MetricCube& cube) {
    const double radius = computeVectorLength(cube.centerMeters);
    const double reach = std::sqrt(3.) * 0.5 * cube.edgeMeters;
    if (radius + reach < grid.outerRadiusMeters) {
        return 0.;
    }
    if (radius - reach > grid.outerRadiusMeters) {
        return cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    }
    // The exterior is purely spherical and independent of the panel scale and axis.
    const auto boundary = curvedCut(cube, radius, radius, 0., grid.outerRadiusMeters, 1);
    return sumFaces(cube, [&](const FacePolygon& face, Vector3Double normal) {
        return capIntegral(face, boundary, computeDotProduct(normal, cube.centerMeters) + 0.5 * cube.edgeMeters,
                           faceTolerance(cube));
    });
}

} // namespace derivean::world::intersection
