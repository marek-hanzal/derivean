#include "motion-contact/fn/ContactConstraints.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
using world::ExactPosition;

std::optional<CornerVectors> normalLoad(const world::MaterialVolume& volume, const ExactPosition& position,
                                        world::Vector3Double normal) {
    std::array<ExactPosition, 4> corners;
    std::ranges::transform(volume.cornersMeters, corners.begin(), world::exactPlanePosition);
    CornerVectors result;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto& origin = corners[(corner + 1) % 4];
        const auto area = world::faceCrossProduct(world::faceDifference(corners[(corner + 2) % 4], origin),
                                                  world::faceDifference(corners[(corner + 3) % 4], origin));
        const auto height = world::faceDotProduct(area, world::faceDifference(corners[corner], origin));
        if (height == 0) {
            return std::nullopt;
        }
        const boost::multiprecision::cpp_rational weight =
            world::faceDotProduct(area, world::faceDifference(position, origin)) / height;
        if (weight < 0 || weight > 1) {
            return std::nullopt;
        }
        result[corner] = scaleVector(normal, world::roundRationalToBinary64(weight));
    }
    return result;
}

std::expected<world::moving::ContactInstant, MotionError> contactSupport(const world::MatterView& view,
                                                                         const MotionContact& contact) {
    const auto& first = view->fields->extents[contact.firstPoint];
    const auto& second = view->fields->extents[contact.secondPoint];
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

std::expected<std::vector<ContactConstraint>, MotionError> contactConstraints(const world::MatterView& atContact,
                                                                              const MotionContact& contact) {
    auto support = contactSupport(atContact, contact);
    if (!support) {
        return std::unexpected(support.error());
    }
    const auto& extents = atContact->fields->extents;
    const auto normal = support->unitNormalFromFirst;
    auto& polygon = support->polygonMeters;
    std::ranges::sort(polygon);
    polygon.erase(std::unique(polygon.begin(), polygon.end()), polygon.end());
    polygon.insert(polygon.begin(), support->positionMeters);
    std::vector<ContactConstraint> result;
    for (const auto& position : polygon) {
        auto first = normalLoad(extents[contact.firstPoint], position, scaleVector(normal, -1));
        auto second = normalLoad(extents[contact.secondPoint], position, normal);
        if (!first || !second) {
            return std::unexpected(MotionError{"contact point outside a material owner", contact.firstPoint});
        }
        result.push_back({*first, *second});
    }
    return result;
}
} // namespace derivean::simulation::motion
