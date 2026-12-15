#include "motion-accuracy-contact/fn/MixedContacts.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-accuracy-contact/constant/MaximumRelativeOpposingSpeed.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "refinement-numerics/fn/OutwardRounding.hpp"
#include <algorithm>
#include <array>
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

// A joined face has the same three nodal velocities. A distinct contact needs at least three
// coplanar corners of another owner. Leave positive area and both traces to S09d.
bool potentialContact(const world::MatterSnapshot& matter, const MotionMesh& mesh, std::uint32_t point) {
    const auto& volume = matter.fields->extents[point];
    for (std::size_t opposite = 0; opposite < volume.cornersMeters.size(); ++opposite) {
        if (mesh.neighbors[point][opposite]) {
            continue;
        }
        const auto& corners = volume.cornersMeters;
        const std::array face{corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4]};
        const auto bounds = world::volumeBounds({{face[0], face[1], face[2], face[0]}});
        const auto side = [&](Vector3Double position) {
            return std::ranges::find(face, position) != face.end()
                       ? 0
                       : world::orientationSign({face[0], face[1]}, {face[0], face[2]}, {face[0], position});
        };
        const auto interior = side(corners[opposite]);
        for (const auto other : world::closedCandidates(matter, bounds)) {
            const auto& adjacent = matter.fields->extents[other];
            if (other == point || !world::boxesOverlap(bounds, volumeBounds(adjacent), true)) {
                continue;
            }
            unsigned onPlane = 0;
            for (const auto corner : adjacent.cornersMeters) {
                const auto direction = side(corner);
                if (direction == interior) {
                    onPlane = 0;
                    break;
                }
                onPlane += direction == 0;
            }
            if (onPlane == 3) {
                return true;
            }
        }
    }
    return false;
}

// Use the very same nodal velocities as the next drift. Partial contact vertices can be
// non-binary intersections of face edges, so retain all barycentric weights as exact fractions.
world::ExactPosition velocityAtVertex(const world::MaterialVolume& owner, const CornerVectors& velocities,
                                      const world::ExactPosition& position) {
    std::array<world::ExactPosition, 4> corners;
    for (std::size_t corner = 0; corner < corners.size(); ++corner) {
        corners[corner] = world::exactMaterialFieldPosition(owner.cornersMeters[corner]);
        if (corners[corner] == position) {
            return world::exactMaterialFieldPosition(velocities[corner]);
        }
    }
    const auto offset = [&](std::size_t corner) {
        return world::faceDifference(corners[corner], corners[0]);
    };
    const auto origin = world::exactMaterialFieldPosition(velocities[0]);
    auto result = origin;
    for (std::size_t corner = 1; corner < corners.size(); ++corner) {
        const auto normal = world::faceCrossProduct(offset(corner % 3 + 1), offset((corner + 1) % 3 + 1));
        const world::ExactMaterialFieldNumber weight =
            world::faceDotProduct(normal, world::faceDifference(position, corners[0])) /
            world::faceDotProduct(normal, offset(corner));
        const auto increment = world::faceDifference(world::exactMaterialFieldPosition(velocities[corner]), origin);
        for (std::size_t axis = 0; axis < result.size(); ++axis) {
            result[axis] += weight * increment[axis];
        }
    }
    return result;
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
    const auto& polygon = contacts.exactPolygonsMeters[index];
    const auto normal = world::twiceContactAreaVector(polygon);
    world::ExactMaterialFieldNumber closing = 0;
    world::ExactMaterialFieldNumber opening = 0;
    for (const auto& vertex : polygon) {
        const auto read = [&](std::uint32_t point) {
            return velocityAtVertex(contacts.fields->extents[point], velocities[point], vertex);
        };
        // The common normal magnitude cancels from the dimensionless error. Do the sign tests
        // before rounding the normal or subtracting a large shared tangential velocity.
        const auto rate = world::faceDotProduct(world::faceDifference(read(first), read(second)), normal);
        closing = std::max(closing, rate);
        opening = std::max(opening, world::ExactMaterialFieldNumber(-rate));
    }
    const auto& opposite = std::min(closing, opening);
    if (opposite > 0) {
        // Distance to the nearest single-sign normal trace, relative to its range. See docs/planet-adaptation.md.
        const auto error = refinement::finiteOutwardBound(opposite / (closing + opening), true);
        if (!error) {
            return std::unexpected("unrepresentable relative normal contact error");
        }
        if (*error > maximumRelativeOpposingSpeed) {
            const double speed = world::roundFaceRoot(opposite * opposite / world::faceDotProduct(normal, normal));
            if (!(speed > 0 && std::isfinite(speed))) {
                return std::unexpected("unrepresentable opposing normal speed");
            }
            output.push_back({first, second, speed, *error});
        }
    }
    return {};
}
} // namespace

std::expected<std::vector<MixedContact>, std::string> mixedContacts(const world::MatterView& matter,
                                                                    std::stop_token cancellation) {
    const auto& fields = *matter->fields;
    // A resting inventory remains at rest under node sharing. For moving owners, use the canonical
    // velocities after sharing even when all incoming traces were individually uniform.
    if (fields.fieldGradients.empty() && std::ranges::all_of(fields.momentumKilogramMetersPerSecond, [](auto momentum) {
            return momentum == Vector3Double{};
        })) {
        return {};
    }
    const auto mesh = connectMotion(fields);
    if (!mesh) {
        return std::unexpected(mesh.error().reason);
    }
    std::vector<MixedContact> output;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        if (cancellation.stop_requested()) {
            return std::unexpected("motion contact inspection cancelled");
        }
        if (!world::hasOnlyNonMassGradients(world::pointFieldGradients(fields, point))) {
            return std::unexpected(std::format("owner {} has no affine velocity guarantee for contact", point));
        }
        if (!varying(mesh->velocities[point]) || !potentialContact(*matter, *mesh, point)) {
            continue;
        }
        const auto contacts = world::readMatterContactsWithExactCentroids(matter, point, matter->layout.coverage);
        if (!contacts) {
            return std::unexpected(contacts.error());
        }
        for (std::size_t index = 0; index < contacts->patches.size(); ++index) {
            if (const auto other = contacts->patches[index].oppositePoint) {
                if (auto result = inspectContact(output, mesh->velocities, *contacts, index); !result) {
                    return std::unexpected(std::format("contact {} and {}: {}", point, *other, result.error()));
                }
            }
        }
    }
    return output;
}
} // namespace derivean::simulation::motion::accuracy
