#include "world-fracture/fn/FaultSection.hpp"
#include "world-frame/fn/Transform.hpp"
#include "world-grid/fn/Panel.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

Vector3Double wallOffset(const FaultSection& section, double fraction) {
    return scaleVector({section.openingMeters, section.strikeSlipMeters, section.verticalSlipMeters}, fraction);
}

FaultWall wall(const FaultSection& section, double fraction) {
    const auto offset = wallOffset(section, fraction);
    const auto corner = [&](double alongStrikeMeters, double depthMeters) {
        return planetPosition(section.frame, addVectors(offset, {0., alongStrikeMeters, -depthMeters}));
    };
    const double halfLength = section.lengthMeters * .5;
    return {corner(-halfLength, 0.), corner(halfLength, 0.), corner(-halfLength, section.depthMeters),
            corner(halfLength, section.depthMeters)};
}

double overlapArea(const FaultSection& section) {
    // Intersection of equal intervals after relative translation along each in-plane axis.
    return std::max(0., section.lengthMeters - std::abs(section.strikeSlipMeters)) *
           std::max(0., section.depthMeters - std::abs(section.verticalSlipMeters));
}

bool properBasis(const MaterialFrame& frame) {
    const auto& [normal, strike, up] = frame.axes;
    const auto unit = [](Vector3Double axis) {
        return std::abs(computeVectorLengthSquared(axis) - 1.) <= projectionRoundoff;
    };
    return unit(normal) && unit(strike) && unit(up) &&
           std::abs(computeDotProduct(normal, strike)) <= projectionRoundoff &&
           std::abs(computeDotProduct(strike, up)) <= projectionRoundoff &&
           std::abs(computeDotProduct(up, normal)) <= projectionRoundoff &&
           computeDotProduct(computeCrossProduct(up, normal), strike) > 0.;
}

FaultSection transformSection(const MaterialFrame& frame, FaultSection section, auto transformPoint,
                              auto transformVector) {
    // Baraff (1997), section 2.1, equation 2-1. Only the anchor receives the translation.
    MaterialFrame result{transformPoint(frame, section.frame.originMeters), section.frame.axes};
    for (auto& axis : result.axes) {
        axis = transformVector(frame, axis);
    }
    // Repeated transfers accumulate roundoff. Restore the right-handed triad only for a
    // composition of proper rotations, so a malformed input cannot be silently repaired.
    if (!properBasis(result) && properBasis(frame) && properBasis(section.frame)) {
        auto& [normal, strike, up] = result.axes;
        normal = normalizeVector(normal);
        strike = normalizeVector(computeCrossProduct(up, normal));
        up = normalizeVector(computeCrossProduct(normal, strike));
    }
    section.frame = result;
    return section;
}

Vector3Double absoluteCoordinates(Vector3Double point) {
    return {std::abs(point.coordinateX), std::abs(point.coordinateY), std::abs(point.coordinateZ)};
}

} // namespace

bool validFaultSection(const FaultSection& section) {
    const double area = section.lengthMeters * section.depthMeters;
    return section.lengthMeters > 0. && section.depthMeters > 0. && section.openingMeters >= 0. && area > 0. &&
           std::isfinite(area) && std::isfinite(overlapArea(section) * section.openingMeters) &&
           std::isfinite(computeVectorLengthSquared(section.frame.originMeters)) &&
           std::isfinite(computeVectorLengthSquared(wallOffset(section, 1.))) && properBasis(section.frame);
}

FaultSection localFaultSection(const MaterialFrame& frame, FaultSection section) {
    return transformSection(frame, section, localPosition, localVector);
}

FaultSection planetFaultSection(const MaterialFrame& frame, FaultSection section) {
    return transformSection(frame, section, planetPosition, planetVector);
}

std::optional<FaultGeometry> faultGeometry(const FaultSection& section) {
    if (!validFaultSection(section)) {
        return {};
    }
    const double overlap = overlapArea(section);
    return FaultGeometry{wall(section, -.5), wall(section, .5), overlap, overlap * section.openingMeters};
}

std::optional<FaultClearance> faultClearance(const FaultSection& section, Vector3Double pointMeters) {
    if (!validFaultSection(section) || !std::isfinite(computeVectorLengthSquared(pointMeters))) {
        return {};
    }
    const auto point = localPosition(section.frame, pointMeters);
    // Bound roundoff on each dot product separately. A remote translation perpendicular to
    // an axis need not reduce its precision. Unresolved rims and faces cannot certify an opening.
    const auto scale = addVectors(absoluteCoordinates(section.frame.originMeters), absoluteCoordinates(pointMeters));
    const auto uncertainty = [&](Vector3Double axis) {
        return projectionRoundoff * computeDotProduct(absoluteCoordinates(axis), scale);
    };
    const auto& [normal, strike, up] = section.frame.axes;
    const auto distance = [&](double fraction) -> std::optional<double> {
        const auto relative = subtractVectors(point, wallOffset(section, fraction));
        if (section.lengthMeters * .5 - std::abs(relative.coordinateY) <= uncertainty(strike) ||
            -relative.coordinateZ <= uncertainty(up) || section.depthMeters + relative.coordinateZ <= uncertainty(up)) {
            return {};
        }
        const double signedDistance = fraction < 0. ? relative.coordinateX : -relative.coordinateX;
        return std::abs(signedDistance) <= uncertainty(normal) ? 0. : signedDistance;
    };
    const auto first = distance(-.5);
    const auto second = distance(.5);
    return FaultClearance{first, second, first && second && *first > 0. && *second > 0.};
}

std::optional<ContactMotion> resolveContactMotion(const MaterialContact& contact,
                                                  std::span<const Vector3Double> displacementsMeters) {
    if (contact.first == contact.second || contact.first >= displacementsMeters.size() ||
        contact.second >= displacementsMeters.size() || !(contact.areaSquareMeters > 0.) ||
        !std::isfinite(contact.areaSquareMeters)) {
        return {};
    }
    // Stefansson, Berre & Keilegavlen (2021), section 2.3, equations 26 and 28.
    // On a curved contact the scalar area can exceed the magnitude of the integrated normal.
    const auto jump = subtractVectors(displacementsMeters[contact.second], displacementsMeters[contact.first]);
    const auto& area = contact.areaVectorSquareMeters;
    // C++ [c.math.hypot3]. Squaring tiny areas directly can underflow before taking the root.
    const double magnitude = std::hypot(area.coordinateX, area.coordinateY, area.coordinateZ);
    if (!std::isnormal(magnitude) || !std::isfinite(computeVectorLengthSquared(jump))) {
        return {};
    }
    const auto normal = scaleVector(area, 1. / magnitude);
    const double separation = computeDotProduct(jump, normal);
    return ContactMotion{normal, separation, subtractVectors(jump, scaleVector(normal, separation))};
}

} // namespace derivean::world
