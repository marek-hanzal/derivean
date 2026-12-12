#include "world-contact/fn/SurfaceIntegral.hpp"
#include "world-cut/fn/SphericalWindow.hpp"

namespace derivean::world::intersection {

SurfaceMeasure planeArea(const ContactWindow& window, const MetricCube& cube, CutPlane wall) {
    if (!window.cuts.empty()) {
        const double area = clippedMeasure(window, cube, &wall);
        return {area, scaleVector(wall.normal, area)};
    }
    const auto face = section(window, cube, wall);
    if (!face.count) {
        return {};
    }
    const auto constant = [](Vector3Double) {
        return SurfaceMeasure{1., {}};
    };
    // The plane at the central join is already a half-space of the window.
    double area = window.lower && window.lower->sphereMeters > 0.
                      ? integrateCapSide(face, *window.lower, cube.edgeMeters, constant).area
                      : integrateFace(face, triangleArea);
    if (window.upper) {
        area -= integrateCapSide(face, *window.upper, cube.edgeMeters, constant).area;
    }
    return {area, scaleVector(wall.normal, area)};
}

// Radial projection onto rho = a / cosine + b. Project the exterior faces with signed
// solid angle. Entry and exit cancel on rays that do not cross the cut within the window.
SurfaceMeasure capArea(const ContactWindow& window, const MetricCube& cube, const RadialCut& cut) {
    if (!window.cuts.empty()) {
        if (cut.planeMeters != 0.) {
            return {std::numeric_limits<double>::quiet_NaN(), {}};
        }
        return carriedArea(window, cube, {cut.center, sphereResidual(cut, {}), true});
    }
    SurfaceMeasure result;
    std::array<double, 3> components{};
    components[std::abs(cut.outwardAxis) - 1] = cut.outwardAxis > 0 ? 1. : -1.;
    const Vector3Double axis{components[0], components[1], components[2]};
    for (const auto& plane : window.planes) {
        const double distance = computeDotProduct(plane.normal, cube.centerMeters) + plane.distanceMeters;
        if (distance == 0.) {
            continue;
        }
        const auto face = section(window, cube, plane);
        const auto projected = [&](Vector3Double offset) {
            const auto point = addVectors(cube.centerMeters, offset);
            const double radius = computeVectorLength(point);
            const auto ray = scaleVector(point, 1. / radius);
            const double cosine = computeDotProduct(ray, axis);
            const double target =
                cut.planeMeters == 0. ? cut.sphereMeters : cut.planeMeters / cosine + cut.sphereMeters;
            const auto tangent = subtractVectors(axis, scaleVector(ray, cosine));
            const auto normal =
                cut.planeMeters == 0.
                    ? ray
                    : addVectors(ray, scaleVector(tangent, cut.planeMeters / (target * cosine * cosine)));
            const double ratio = target / radius;
            const double weight = distance / radius * ratio * ratio;
            return SurfaceMeasure{weight * computeVectorLength(normal), scaleVector(normal, weight)};
        };
        result = result + integrateCapSide(face, cut, cube.edgeMeters, projected);
    }
    return result;
}
} // namespace derivean::world::intersection
