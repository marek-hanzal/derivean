#include "motion-accuracy-contact/fn/MixedContacts.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <span>

namespace derivean::simulation::motion::accuracy {
namespace {
using world::Vector3Double;

bool varying(const CornerVectors& velocities) {
    return std::ranges::any_of(velocities, [&](auto value) {
        return value != velocities.front();
    });
}

// Local velocity scale in m/s. Its difference form excludes the bulk frame velocity.
double velocitySpan(const CornerVectors& first, const CornerVectors& second) {
    auto lower = first.front();
    auto upper = lower;
    for (const auto* owner : {&first, &second}) {
        for (const auto velocity : *owner) {
            for (const auto axis : world::coordinateAxes) {
                lower.*axis = std::min(lower.*axis, velocity.*axis);
                upper.*axis = std::max(upper.*axis, velocity.*axis);
            }
        }
    }
    const auto difference = subtractVectors(upper, lower);
    return std::hypot(difference.coordinateX, difference.coordinateY, difference.coordinateZ);
}

std::expected<Vector3Double, std::string> velocityAtVertex(const world::MaterialFields& fields,
                                                           const CornerVectors& velocities, std::uint32_t point,
                                                           Vector3Double position, const world::ExactPosition& exact) {
    const auto& corners = fields.extents[point].cornersMeters;
    const auto found = std::ranges::find(corners, position);
    if (found != corners.end() && world::exactMaterialFieldPosition(position) == exact) {
        return velocities[static_cast<std::size_t>(found - corners.begin())];
    }
    const auto trace = world::sampleExactMaterialField(fields, point, exact);
    if (!trace || !trace->velocityMetersPerSecond) {
        return std::unexpected(trace ? "undefined contact velocity" : trace.error());
    }
    return *trace->velocityMetersPerSecond;
}

std::expected<void, std::string> inspectContact(std::vector<MixedContact>& output,
                                                std::span<const CornerVectors> velocities,
                                                const world::MatterContactReading& contacts, std::size_t index) {
    const auto& patch = contacts.patches[index];
    const auto first = contacts.point;
    const auto second = *patch.oppositePoint;
    if (second < first && varying(velocities[second])) {
        return {};
    }
    if (!world::hasOnlyNonMassGradients(world::pointFieldGradients(*contacts.fields, second))) {
        return std::unexpected("mixed contact requires affine velocity on both sides");
    }
    double closing = 0;
    double opening = 0;
    for (std::size_t vertex = 0; vertex < patch.polygonMeters.size(); ++vertex) {
        const auto read = [&](std::uint32_t point) {
            return velocityAtVertex(*contacts.fields, velocities[point], point, patch.polygonMeters[vertex],
                                    contacts.exactPolygonsMeters[index][vertex]);
        };
        const auto left = read(first);
        const auto right = read(second);
        if (!left || !right) {
            return std::unexpected(!left ? left.error() : right.error());
        }
        const double rate = computeDotProduct(subtractVectors(*left, *right), patch.outwardUnitNormal);
        if (!std::isfinite(rate)) {
            return std::unexpected("unrepresentable normal contact speed");
        }
        closing = std::max(closing, rate);
        opening = std::max(opening, -rate);
    }
    // Distance in the maximum norm to either one-sign cone. See docs/motion-adapt.md.
    const double opposite = std::min(closing, opening);
    if (opposite > 0) {
        const double scale = velocitySpan(velocities[first], velocities[second]);
        if (!(scale > 0 && std::isfinite(scale))) {
            return std::unexpected("unrepresentable contact velocity span");
        }
        const double error = opposite / scale;
        if (error > MotionLimits{}.maximumRelativeError) {
            output.push_back({first, second, opposite, error});
        }
    }
    return {};
}
} // namespace

std::expected<std::vector<MixedContact>, std::string> mixedContacts(const world::MatterView& matter,
                                                                    std::stop_token cancellation) {
    const auto& fields = *matter->fields;
    // Two uniform traces have a constant normal rate on every common polygon.
    if (fields.fieldGradients.empty()) {
        return {};
    }
    const auto velocities = motionVelocities(fields);
    if (!velocities) {
        return std::unexpected(velocities.error().reason);
    }
    std::vector<MixedContact> output;
    for (const auto& range : fields.fieldGradientRanges) {
        const auto point = range.point;
        if (cancellation.stop_requested()) {
            return std::unexpected("motion contact inspection cancelled");
        }
        if (!world::hasOnlyNonMassGradients(world::pointFieldGradients(fields, point))) {
            return std::unexpected(std::format("owner {} has no affine velocity guarantee for contact", point));
        }
        if (!varying((*velocities)[point])) {
            continue;
        }
        const auto contacts = world::readMatterContactsWithExactCentroids(matter, point, matter->layout.coverage);
        if (!contacts) {
            return std::unexpected(contacts.error());
        }
        for (std::size_t index = 0; index < contacts->patches.size(); ++index) {
            if (const auto other = contacts->patches[index].oppositePoint) {
                if (auto result = inspectContact(output, *velocities, *contacts, index); !result) {
                    return std::unexpected(std::format("contact {} and {}: {}", point, *other, result.error()));
                }
            }
        }
    }
    return output;
}
} // namespace derivean::simulation::motion::accuracy
