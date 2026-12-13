#include "insert-motion/fn/ReceiverAperture.hpp"

#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-cut/fn/SpherePolynomial.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::magma::inserts {
namespace {
using namespace world;

// Extremise the sphere polynomial on the illuminated square, independent
// of how far the incident front would have penetrated the insert.
std::optional<bool> uniformFace(const MetricCube& cube, const CarriedCut& cut, Vector3Double normal) {
    const double half = .5 * cube.edgeMeters;
    auto nearest = scaleVector(normal, -half);
    auto farthest = nearest;
    for (const auto& axis : cube.axes) {
        if (std::abs(computeDotProduct(axis, normal)) > projectionRoundoff) {
            continue;
        }
        const double component = computeDotProduct(axis, cut.center);
        nearest = addVectors(nearest, scaleVector(axis, std::clamp(-component, -half, half)));
        farthest = addVectors(farthest, scaleVector(axis, std::copysign(half, component)));
    }
    if (evaluateSphere(cut.center, 0., nearest, cut.residual) >= 0.) {
        return !cut.inside;
    }
    if (evaluateSphere(cut.center, 0., farthest, cut.residual) <= 0.) {
        return cut.inside;
    }
    return {};
}

// Fit one straight aperture of the same exposed area on the square.
// This first-order transverse approximation preserves the circle's area
// and projected orientation without changing owner with penetration depth.
std::optional<CutPlane> transverseBoundary(const MetricCube& cube, const CarriedCut& cut, Vector3Double normal) {
    const double axial = computeDotProduct(cut.center, normal);
    if (std::abs(axial) > projectionRoundoff * computeVectorLength(cut.center)) {
        return {}; // An inclined internal wall also needs secondary scattering.
    }
    auto tangent = normalizeVector(subtractVectors(cut.center, scaleVector(normal, axial)));
    if (!cut.inside) {
        tangent = scaleVector(tangent, -1.);
    }
    ContactWindow window{};
    const double half = .5 * cube.edgeMeters;
    for (const auto& axis : cube.axes) {
        for (double sign : {-1., 1.}) {
            window.planes.push_back({scaleVector(axis, sign), half});
        }
    }
    const CutPlane wall{scaleVector(normal, -1.), half};
    window.cuts.push_back(cut);
    const double area = intersection::planeArea(window, cube, wall).area;
    if (!(area > 0. && area < cube.edgeMeters * cube.edgeMeters)) {
        return {};
    }
    window.cuts.clear();
    auto& line = window.planes.emplace_back(CutPlane{tangent, 0.});
    double lower = -cube.edgeMeters;
    double upper = cube.edgeMeters;
    while (upper - lower > projectionRoundoff * cube.edgeMeters) {
        line.distanceMeters = std::midpoint(lower, upper);
        const double size = intersection::planeArea(window, cube, wall).area;
        (size < area ? lower : upper) = line.distanceMeters;
    }
    return line;
}
} // namespace

bool receiverAperture(const InsertBody& body, const FacePulse& pulse, std::optional<FacePulse>& first,
                      std::optional<FacePulse>& second) {
    const auto& cube = body.cube;
    const auto cut = positionedCut(*body.cut, {cube.centerMeters, cube.axes}, cube.centerMeters);
    if (const auto uniform = uniformFace(cube, cut, pulse.normal)) {
        (*uniform ? first : second) = pulse;
        return true;
    }
    auto line = transverseBoundary(cube, cut, pulse.normal);
    if (!line) {
        return false;
    }
    line->distanceMeters += computeDotProduct(subtractVectors(cube.centerMeters, pulse.originMeters), line->normal);
    std::vector<FacePulse> complement;
    if (!splitPulse(pulse, *line, complement, first)) {
        return false;
    }
    if (!complement.empty()) {
        second = std::move(complement.front());
    }
    return true;
}

bool supportedPath(const InsertBody& body, const FacePulse& pulse) {
    const auto& cube = body.cube;
    const auto cut = positionedCut(*body.cut, {cube.centerMeters, cube.axes}, cube.centerMeters);
    const auto first = uniformFace(cube, cut, pulse.normal);
    if (!first) {
        return std::abs(computeDotProduct(cut.center, pulse.normal)) <=
               projectionRoundoff * computeVectorLength(cut.center);
    }
    // A hidden interface needs a second characteristic with its own time
    // of flight. Reject even if the opening pulse was already inside.
    const auto boundary = positionedCut(*body.cut, {cube.centerMeters, cube.axes}, pulse.originMeters);
    std::optional<FacePulse> primary;
    std::vector<FacePulse> secondary;
    auto side = boundary;
    if (!*first) {
        side.inside = !side.inside;
    }
    return splitPulse(pulse, side, secondary, primary) && secondary.empty();
}
} // namespace derivean::simulation::magma::inserts
