#include "motion-contact/fn/ContactConstraints.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
std::expected<world::moving::ContactInstant, MotionError> contactSupport(
    const world::MatterView& view, const MotionContact& contact, std::span<const world::MaterialVolume> trajectoryEnd) {
    const auto& first = view->fields->extents[contact.firstPoint];
    const auto& second = view->fields->extents[contact.secondPoint];
    if (!trajectoryEnd.empty() && contact.timeFraction > 0) {
        world::moving::CornerPaths paths;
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
        auto event = world::moving::sweptContact(paths, false);
        if (!event || !*event || (*event)->timeFraction != contact.timeFraction ||
            world::roundExactPosition((*event)->positionMeters) != contact.positionMeters ||
            (*event)->unitNormalFromFirst != contact.unitNormalFromFirst) {
            return std::unexpected(MotionError{"no matching swept impact", contact.firstPoint});
        }
        return std::move(**event);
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
    auto feature = world::moving::touchingFeature(first, second);
    if (!feature) {
        return std::unexpected(
            MotionError{"impact requires closed material support with owner " + std::to_string(contact.secondPoint),
                        contact.firstPoint});
    }
    return std::move(*feature);
}
} // namespace

std::expected<std::vector<ContactConstraint>, MotionError> contactConstraints(
    const world::MatterView& atContact, const MotionContact& contact,
    std::span<const world::MaterialVolume> trajectoryEnd) {
    if (!atContact || !atContact->fields || contact.firstPoint >= atContact->fields->extents.size() ||
        contact.secondPoint >= atContact->fields->extents.size() || contact.firstPoint == contact.secondPoint ||
        (!trajectoryEnd.empty() && atContact->fields->extents.size() != trajectoryEnd.size())) {
        return std::unexpected(MotionError{"invalid swept impact owners", contact.firstPoint});
    }
    auto support = contactSupport(atContact, contact, trajectoryEnd);
    if (!support) {
        return std::unexpected(support.error());
    }
    const auto& extents = atContact->fields->extents;
    if (trajectoryEnd.empty()) {
        trajectoryEnd = extents;
    }
    auto& polygon = support->polygonMeters;
    std::ranges::sort(polygon);
    polygon.erase(std::unique(polygon.begin(), polygon.end()), polygon.end());
    polygon.insert(polygon.begin(), support->positionMeters);
    std::vector<ContactConstraint> result;
    for (const auto& position : polygon) {
        auto first =
            contactLoad(extents[contact.firstPoint], trajectoryEnd[contact.firstPoint], position, *support, false);
        auto second =
            contactLoad(extents[contact.secondPoint], trajectoryEnd[contact.secondPoint], position, *support, true);
        if (!first || !second) {
            return std::unexpected(MotionError{!first ? first.error() : second.error(), contact.firstPoint});
        }
        if (!*first || !*second) {
            return std::vector<ContactConstraint>{};
        }
        result.push_back({**first, **second});
    }
    return result;
}

std::expected<bool, MotionError> withinMotionContactResolution(
    const world::MatterView& start, const MotionContact& contact,
    std::span<const world::MaterialVolume> trajectoryEnd) try {
    if (trajectoryEnd.empty() || !(contact.timeFraction >= 0 && contact.timeFraction <= 1)) {
        return std::unexpected(MotionError{"invalid trajectory for impact resolution", contact.firstPoint});
    }
    const auto constraints = contactConstraints(start, contact, trajectoryEnd);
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
