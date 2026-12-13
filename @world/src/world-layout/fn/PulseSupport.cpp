#include "world-layout/fn/PulseSupport.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-cut/fn/SpherePolynomial.hpp"
#include "world-flux/fn/Proportion.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

CutPlane reverse(CutPlane plane) {
    return {scaleVector(plane.normal, -1.), -plane.distanceMeters};
}

CarriedCut reverse(CarriedCut cut) {
    cut.inside = !cut.inside;
    return cut;
}

void restrict(FacePulse& pulse, CutPlane plane) {
    if (computeVectorLengthSquared(subtractVectors(pulse.normal, plane.normal)) <=
        projectionRoundoff * projectionRoundoff) {
        pulse.outerMeters = std::min(pulse.outerMeters, plane.distanceMeters);
    } else if (computeVectorLengthSquared(addVectors(pulse.normal, plane.normal)) <=
               projectionRoundoff * projectionRoundoff) {
        pulse.innerMeters = std::max(pulse.innerMeters, -plane.distanceMeters);
    } else {
        pulse.planes.push_back(plane);
    }
}

void restrict(FacePulse& pulse, CarriedCut cut) {
    pulse.cuts.push_back(cut);
}

bool divide(const FacePulse& pulse, const auto& boundary, std::vector<FacePulse>& outside,
            std::optional<FacePulse>& inside) {
    auto before = pulse;
    auto after = pulse;
    restrict(before, boundary);
    restrict(after, reverse(boundary));
    const double first = pulseVolumeCubicMeters(before);
    const double second = pulseVolumeCubicMeters(after);
    const double total = first + second;
    if (!(first >= 0. && second >= 0. && total > 0. && std::isfinite(total))) {
        return false;
    }
    if (second == 0.) {
        inside = pulse;
    } else if (first == 0.) {
        outside.push_back(pulse);
        inside.reset();
    } else {
        const auto share = pulseShare(pulse, first / total);
        before.kineticEnergy = share.kineticEnergy;
        after.kineticEnergy -= share.kineticEnergy;
        before.momentum = share.momentum;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            after.momentum[axis] -= before.momentum[axis];
        }
        outside.push_back(std::move(after));
        inside = std::move(before);
    }
    return true;
}
} // namespace

FacePulse pulseShare(const FacePulse& pulse, double fraction) {
    auto share = pulse;
    constexpr UnsignedCount denominator = UnsignedCount{1} << 64u;
    const auto numerator = static_cast<UnsignedCount>(std::ldexp(fraction, 64));
    share.kineticEnergy = flux::proportion(pulse.kineticEnergy, numerator, denominator);
    for (auto& component : share.momentum) {
        component = flux::proportion(component, numerator, denominator);
    }
    return share;
}

void translatePulse(FacePulse& pulse, double distanceMeters) {
    pulse.innerMeters += distanceMeters;
    pulse.outerMeters += distanceMeters;
    const auto displacement = scaleVector(pulse.normal, distanceMeters);
    for (auto& plane : pulse.planes) {
        plane.distanceMeters += computeDotProduct(plane.normal, displacement);
    }
    for (auto& cut : pulse.cuts) {
        cut.residual = evaluateSphere(cut.center, 0., scaleVector(displacement, -1.), cut.residual);
        cut.center = subtractVectors(cut.center, displacement);
    }
}

bool containsPulsePoint(const FacePulse& pulse, Vector3Double position) {
    const auto offset = subtractVectors(position, pulse.originMeters);
    const auto distance = computeDotProduct(offset, pulse.normal);
    if (distance < pulse.innerMeters || distance >= pulse.outerMeters) {
        return false;
    }
    for (const auto& plane : pulse.planes) {
        const auto normal = plane.normal;
        const double signedDistance = computeDotProduct(normal, offset) - plane.distanceMeters;
        // A shared clipping plane belongs to exactly one half-space.
        if (signedDistance > 0. || (signedDistance == 0. && std::array{normal.coordinateX, normal.coordinateY,
                                                                       normal.coordinateZ} > std::array{0., 0., 0.})) {
            return false;
        }
    }
    return std::ranges::all_of(pulse.cuts, [&](const CarriedCut& cut) {
        return acceptsPoint(cut, offset);
    });
}

double pulseVolumeCubicMeters(const FacePulse& pulse) {
    if (pulse.outerMeters <= pulse.innerMeters) {
        return 0.;
    }
    ContactWindow window{};
    for (const auto& plane : pulse.planes) {
        intersection::restrictWindow(window, plane);
    }
    intersection::restrictWindow(window, {pulse.normal, pulse.outerMeters});
    intersection::restrictWindow(window, {scaleVector(pulse.normal, -1.), -pulse.innerMeters});
    window.cuts = pulse.cuts;
    constexpr std::array axes{Vector3Double{1., 0., 0.}, Vector3Double{0., 1., 0.}, Vector3Double{0., 0., 1.}};
    return intersection::windowVolume(window, {pulse.originMeters, axes, 2. * pulse.reachMeters});
}

bool splitPulse(FacePulse pulse, const MetricCube& cube, std::vector<FacePulse>& outside,
                std::optional<FacePulse>& inside) {
    const auto offset = subtractVectors(cube.centerMeters, pulse.originMeters);
    const auto start = outside.size();
    inside = pulse;
    for (auto axis : cube.axes) {
        for (double sign : {-1., 1.}) {
            const auto normal = scaleVector(axis, sign);
            const CutPlane plane{normal, .5 * cube.edgeMeters + computeDotProduct(normal, offset)};
            auto current = std::move(*inside);
            if (!divide(current, plane, outside, inside)) {
                return false;
            }
            if (!inside) {
                // A disjoint extraction cannot fragment a passing wave.
                outside.resize(start);
                outside.push_back(std::move(pulse));
                return true;
            }
        }
    }
    return true;
}

bool splitPulse(const FacePulse& pulse, CarriedCut cut, std::vector<FacePulse>& outside,
                std::optional<FacePulse>& inside) {
    return divide(pulse, cut, outside, inside);
}

bool splitPulse(const FacePulse& pulse, CutPlane cut, std::vector<FacePulse>& outside,
                std::optional<FacePulse>& inside) {
    return divide(pulse, cut, outside, inside);
}
} // namespace derivean::world
