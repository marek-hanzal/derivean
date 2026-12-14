#include "motion-contact/fn/ContactLoad.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::ExactPosition;
using Fraction = boost::multiprecision::cpp_rational;

Fraction normalSpacing(const ExactPosition& position, const ExactPosition& normal) {
    Fraction total = 0;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto coordinate = std::abs(world::roundRationalToBinary64(position[axis]));
        const auto successor = std::nextafter(coordinate, std::numeric_limits<double>::infinity());
        const auto spacing =
            std::isfinite(successor) ? successor - coordinate : coordinate - std::nextafter(coordinate, 0.);
        total += world::rationalCoordinate(spacing) * abs(normal[axis]);
    }
    return total;
}

std::expected<std::pair<CornerVectors, ExactPosition>, std::string> contactLoad(
    const world::MaterialVolume& start, const world::MaterialVolume& end, const ExactPosition& position,
    const world::moving::ContactInstant& instant, bool second) {
    const auto normal = scaleVector(instant.unitNormalFromFirst, second ? 1 : -1);
    std::array<ExactPosition, 4> corners;
    std::ranges::transform(start.cornersMeters, corners.begin(), world::exactPlanePosition);
    const auto initial = corners;
    auto site = position;
    if (instant.sampleFraction != 0) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto target = world::exactPlanePosition(end.cornersMeters[corner]);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                corners[corner][axis] += instant.sampleFraction * (target[axis] - initial[corner][axis]);
            }
        }
        if (second) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
                site[axis] += instant.secondOffsetMeters[axis];
            }
        }
    }
    CornerVectors result;
    ExactPosition original{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto& origin = corners[(corner + 1) % 4];
        const auto area = world::faceCrossProduct(world::faceDifference(corners[(corner + 2) % 4], origin),
                                                  world::faceDifference(corners[(corner + 3) % 4], origin));
        const auto height = world::faceDotProduct(area, world::faceDifference(corners[corner], origin));
        if (height == 0) {
            return std::unexpected("invalid moving contact barycentric coordinate");
        }
        const Fraction weight = world::faceDotProduct(area, world::faceDifference(site, origin)) / height;
        if (weight < 0 || weight > 1) {
            return std::unexpected("invalid moving contact barycentric coordinate");
        }
        result[corner] = scaleVector(normal, world::roundRationalToBinary64(weight));
        for (std::size_t axis = 0; axis < 3; ++axis) {
            original[axis] += weight * initial[corner][axis];
        }
    }
    return std::pair{result, original};
}
} // namespace

std::expected<std::optional<ContactConstraint>, MotionError> contactLoads(
    std::span<const world::MaterialVolume> start, std::span<const world::MaterialVolume> end,
    const MotionContact& contact, const world::ExactPosition& position, const world::moving::ContactInstant& instant) {
    auto first = contactLoad(start[contact.firstPoint], end[contact.firstPoint], position, instant, false);
    auto second = contactLoad(start[contact.secondPoint], end[contact.secondPoint], position, instant, true);
    if (!first || !second) {
        return std::unexpected(MotionError{!first ? first.error() : second.error(), contact.firstPoint});
    }
    const auto& [firstLoad, firstSite] = *first;
    const auto& [secondLoad, secondSite] = *second;
    if (instant.sampleFraction != 0) {
        // A normal impulse p n contributes p (separation × n) to angular momentum.
        // Bound that arm independently of the gap along n, at the same projected spacing.
        const auto separation = world::faceDifference(secondSite, firstSite);
        const auto normal = world::exactPlanePosition(instant.unitNormalFromFirst);
        const Fraction resolution = (normalSpacing(firstSite, normal) + normalSpacing(secondSite, normal)) / 2;
        const Fraction squaredResolution = resolution * resolution;
        const auto leverArm = world::faceCrossProduct(separation, normal);
        const auto& residual = instant.secondOffsetMeters;
        if (abs(world::faceDotProduct(separation, normal)) > resolution ||
            world::faceDotProduct(leverArm, leverArm) > squaredResolution ||
            world::faceDotProduct(residual, residual) > squaredResolution) {
            return std::nullopt;
        }
    }
    return ContactConstraint{firstLoad, secondLoad};
}
} // namespace derivean::simulation::motion
