#include "motion-contact/fn/ContactConstraints.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
using world::moving::CornerPaths;

bool supported(const CornerPaths& paths, const ContactConstraint& loads, const world::moving::ContactInstant& instant) {
    // A clipped point arbitrarily close to a tip need not belong to an unresolved edge.
    // Every contributing corner must be in the support slab of its own body.
    const auto normal = world::exactPlanePosition(instant.unitNormalFromFirst);
    for (std::size_t corner = 0; corner < paths.size(); ++corner) {
        if (loads[corner / 4][corner % 4] == world::Vector3Double{}) {
            continue;
        }
        auto site = world::exactPlanePosition(paths[corner].front());
        const auto end = world::exactPlanePosition(paths[corner].back());
        for (std::size_t axis = 0; axis < 3; ++axis) {
            site[axis] += instant.sampleFraction * (end[axis] - site[axis]);
        }
        auto offset = world::faceDifference(site, instant.positionMeters);
        if (corner >= 4) {
            offset = world::faceDifference(offset, instant.secondOffsetMeters);
        }
        auto rounded = world::roundExactPosition(site);
        world::Vector3Double spacing;
        for (auto axis : world::coordinateAxes) {
            const double value = std::abs(rounded.*axis);
            const double upper = std::nextafter(value, std::numeric_limits<double>::infinity());
            spacing.*axis = std::isfinite(upper) ? upper - value : value - std::nextafter(value, 0.0);
        }
        const world::ExactPosition magnitude{abs(normal[0]), abs(normal[1]), abs(normal[2])};
        if (abs(world::faceDotProduct(offset, normal)) >
            world::faceDotProduct(world::exactPlanePosition(spacing), magnitude)) {
            return false;
        }
    }
    return true;
}

bool incoming(const CornerPaths& paths, const ContactConstraint& loads) {
    // Test the witnessed motion, independently of any later change of velocity by another impact.
    boost::multiprecision::cpp_rational travel;
    for (std::size_t corner = 0; corner < paths.size(); ++corner) {
        const auto displacement = world::faceDifference(world::exactPlanePosition(paths[corner].back()),
                                                        world::exactPlanePosition(paths[corner].front()));
        travel += world::faceDotProduct(displacement, world::exactPlanePosition(loads[corner / 4][corner % 4]));
    }
    return travel < 0;
}

std::expected<void, MotionError> extendSupport(const CornerPaths& paths, const MotionContact& contact,
                                               std::span<const world::MaterialVolume> start,
                                               std::span<const world::MaterialVolume> end,
                                               const world::moving::ContactInstant& instant,
                                               std::vector<ContactConstraint>& rows) {
    const auto sites = world::moving::projectedContactSites(paths, instant);
    auto candidate = instant;
    std::vector<ContactConstraint> projected;
    for (const auto& [first, second] : sites) {
        candidate.secondOffsetMeters = world::faceDifference(second, first);
        const auto loads = contactLoads(start, end, contact, first, candidate);
        if (!loads) {
            return std::unexpected(loads.error());
        }
        if (*loads && incoming(paths, **loads) && supported(paths, **loads, instant) &&
            std::ranges::find(projected, **loads) == projected.end()) {
            projected.push_back(**loads);
        }
    }
    if (projected.size() < 2) {
        // At a point, the two incident corners can support a common axis despite
        // a sub-spacing shift of the incident face. Check both witnesses separately.
        if (incoming(paths, rows.front())) {
            const auto corner = world::moving::cornerContactCandidate(paths, instant);
            if (corner) {
                const auto loads = contactLoads(start, end, contact, corner->positionMeters, *corner);
                if (!loads) {
                    return std::unexpected(loads.error());
                }
                if (*loads && incoming(paths, **loads)) {
                    rows.assign(2, **loads);
                }
            }
        }
        return {};
    }
    // A tilted feature can have distinct offsets at the two ends of the same unresolved edge.
    // Combine its admissible loads, never reuse the offset of one end at the other.
    ContactConstraint center{};
    for (const auto& loads : projected) {
        for (std::size_t owner = 0; owner < center.size(); ++owner) {
            for (std::size_t corner = 0; corner < center[owner].size(); ++corner) {
                auto& entry = center[owner][corner];
                entry =
                    addVectors(entry, scaleVector(loads[owner][corner], 1.0 / static_cast<double>(projected.size())));
            }
        }
    }
    rows.front() = center;
    rows.insert(rows.end(), projected.begin(), projected.end());
    return {};
}

std::expected<std::optional<world::moving::ContactInstant>, MotionError> contactSupport(
    const world::MatterView& view, const MotionContact& contact, std::span<const world::MaterialVolume> trajectoryEnd,
    bool sameComponent, CornerPaths& paths) {
    const auto& first = view->fields->extents[contact.firstPoint];
    const auto& second = view->fields->extents[contact.secondPoint];
    if (!trajectoryEnd.empty()) {
        const auto& firstEnd = trajectoryEnd[contact.firstPoint];
        const auto& secondEnd = trajectoryEnd[contact.secondPoint];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            paths[corner] = {first.cornersMeters[corner], firstEnd.cornersMeters[corner]};
            paths[corner + 4] = {second.cornersMeters[corner], secondEnd.cornersMeters[corner]};
        }
        if (!std::ranges::all_of(firstEnd.cornersMeters, world::finitePosition) ||
            !std::ranges::all_of(secondEnd.cornersMeters, world::finitePosition) ||
            !world::moving::preservesOrientation(first, firstEnd) ||
            !world::moving::preservesOrientation(second, secondEnd)) {
            return std::unexpected(MotionError{"invalid impact predictor", contact.firstPoint});
        }
        auto event = world::moving::sweptContact(paths, sameComponent);
        if (!event || !*event || (*event)->timeFraction != contact.timeFraction ||
            world::roundExactPosition((*event)->positionMeters) != contact.positionMeters ||
            (*event)->unitNormalFromFirst != contact.unitNormalFromFirst) {
            return std::unexpected(MotionError{"no matching swept impact", contact.firstPoint});
        }
        if ((*event)->sampleFraction > 0) {
            return std::move(**event);
        }
    }
    auto reading = world::readMatterContactsWithExactCentroids(view, static_cast<std::uint32_t>(contact.firstPoint),
                                                               volumeBounds(first));
    if (!reading) {
        return std::unexpected(MotionError{reading.error(), contact.firstPoint});
    }
    for (std::size_t index = 0; index < reading->patches.size(); ++index) {
        const auto& patch = reading->patches[index];
        if (patch.oppositePoint == contact.secondPoint) {
            return world::moving::ContactInstant{0, std::move(reading->exactCentroidsMeters[index]),
                                                 std::move(reading->exactPolygonsMeters[index]),
                                                 patch.outwardUnitNormal};
        }
    }
    // A vertex or edge can block penetration, but has no pressure area and never merges mesh nodes.
    return world::moving::touchingFeature(first, second);
}
} // namespace

std::expected<std::vector<ContactConstraint>, MotionError> contactConstraints(
    const world::MatterView& atContact, const MotionContact& contact,
    std::span<const world::MaterialVolume> trajectoryEnd, bool sameComponent) {
    if (!atContact || !atContact->fields || contact.firstPoint >= atContact->fields->extents.size() ||
        contact.secondPoint >= atContact->fields->extents.size() || contact.firstPoint == contact.secondPoint ||
        (!trajectoryEnd.empty() && atContact->fields->extents.size() != trajectoryEnd.size())) {
        return std::unexpected(MotionError{"invalid swept impact owners", contact.firstPoint});
    }
    CornerPaths paths;
    auto support = contactSupport(atContact, contact, trajectoryEnd, sameComponent, paths);
    if (!support) {
        return std::unexpected(support.error());
    }
    if (!*support) {
        return std::vector<ContactConstraint>{};
    }
    const auto& extents = atContact->fields->extents;
    if (trajectoryEnd.empty()) {
        trajectoryEnd = extents;
    }
    auto polygon = (*support)->polygonMeters;
    std::ranges::sort(polygon);
    polygon.erase(std::unique(polygon.begin(), polygon.end()), polygon.end());
    polygon.insert(polygon.begin(), (*support)->positionMeters);
    std::vector<ContactConstraint> result;
    for (const auto& position : polygon) {
        auto loads = contactLoads(extents, trajectoryEnd, contact, position, **support);
        if (!loads) {
            return std::unexpected(loads.error());
        }
        if (!*loads) {
            return std::vector<ContactConstraint>{};
        }
        result.push_back(**loads);
    }
    if ((*support)->sampleFraction > 0 && polygon.size() <= 3) {
        const auto extended = extendSupport(paths, contact, extents, trajectoryEnd, **support, result);
        if (!extended) {
            return std::unexpected(extended.error());
        }
    }
    return result;
}

std::expected<bool, MotionError> withinMotionContactResolution(const world::MatterView& start,
                                                               const MotionContact& contact,
                                                               std::span<const world::MaterialVolume> trajectoryEnd,
                                                               bool sameComponent) try {
    if (trajectoryEnd.empty() || !(contact.timeFraction >= 0 && contact.timeFraction <= 1)) {
        return std::unexpected(MotionError{"invalid trajectory for impact resolution", contact.firstPoint});
    }
    const auto constraints = contactConstraints(start, contact, trajectoryEnd, sameComponent);
    if (!constraints) {
        return std::unexpected(constraints.error());
    }
    return !constraints->empty();
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for impact resolution"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"impact resolution storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
