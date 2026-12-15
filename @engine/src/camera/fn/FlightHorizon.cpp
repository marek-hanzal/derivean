#include "camera/fn/FlightHorizon.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::camera {
std::expected<std::optional<FlightHorizon>, std::string> entryHorizon(const world::MatterView& matter,
                                                                      world::Vector3Double centerMeters,
                                                                      world::Vector3Double siteMeters,
                                                                      const FlightState& targeted) {
    const auto trace = world::readSurfaceTraceRay(matter, targeted.eyeMeters, flightForward(targeted));
    if (!trace) {
        return std::unexpected(trace.error());
    }
    if (trace->crossings.empty()) {
        return std::nullopt;
    }
    const auto& first = trace->crossings.front();
    // Same physical crossing tolerance as checkFlightTarget. An ambiguous edge has no unique up.
    if (!first.crossing.entering || !first.outwardUnitNormal ||
        world::computeVectorLength(world::subtractVectors(first.crossing.positionMeters, siteMeters)) > 0x1p-18) {
        return std::nullopt;
    }
    const auto normal = *first.outwardUnitNormal;
    const auto planes = world::volumePlanes(trace->fields->extents[first.crossing.point]);
    const auto& corners = std::ranges::min_element(planes, {}, [&](const auto& plane) {
                              return world::computeDotProduct(world::normalizeVector(plane.inward), normal);
                          })->cornersMeters;
    const auto centroid =
        world::scaleVector(world::addVectors(world::addVectors(corners[0], corners[1]), corners[2]), 1. / 3);
    const auto centralRadius = world::normalizeVector(world::subtractVectors(centroid, centerMeters));
    // A broad planetary face can slope at the eye while remaining nearly level at its own center.
    if (world::computeDotProduct(normal, centralRadius) < std::cos(5 * std::numbers::pi / 180) ||
        world::computeDotProduct(normal, targeted.outward) < std::numbers::sqrt2 / 2) {
        return std::nullopt;
    }
    double marginMeters = world::computeVectorLength(world::subtractVectors(siteMeters, centerMeters));
    for (std::size_t edge = 0; edge < corners.size(); ++edge) {
        const auto along = world::subtractVectors(corners[(edge + 1) % corners.size()], corners[edge]);
        const auto across = world::normalizeVector(world::computeCrossProduct(normal, along));
        const auto offset = world::subtractVectors(siteMeters, corners[edge]);
        marginMeters = std::min(marginMeters, std::abs(world::computeDotProduct(across, offset)));
    }
    // Only a planetary-scale plane far from a ridge qualifies. See docs/voxel-view.md.
    if (marginMeters < 10'000) {
        return std::nullopt;
    }
    return FlightHorizon{siteMeters, normal, marginMeters / 4};
}
} // namespace derivean::engine::camera
