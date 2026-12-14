#include "motion-contact/fn/ConstrainMotionKick.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "motion-contact/fn/SlidingImpulse.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;

std::optional<SlidingSurface> slidingSurface(const MotionStage& start, const ContactPatch& patch,
                                             std::span<const std::size_t> incidence) {
    if (patch.rows.size() < 4) {
        return std::nullopt;
    }
    const auto& mesh = start.mesh;
    const auto& extents = start.matter->fields->extents;
    SlidingSurface surface{{patch.contact.firstPoint, patch.contact.secondPoint}, {}, {}};
    double uncertainty = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = surface.owners[side];
        if (incidence[owner] != 1 || std::ranges::any_of(mesh.neighbors[owner], [](auto other) {
                return other.has_value();
            })) {
            return std::nullopt;
        }
        const auto& loads = patch.rows.front()[side];
        const auto opposite = std::ranges::find(loads, Vector3Double{});
        if (opposite == loads.end()) {
            return std::nullopt;
        }
        const auto index = static_cast<std::size_t>(opposite - loads.begin());
        surface.oppositeCorners[side] = index;
        if (side == 0) {
            const auto corner = [&](std::size_t offset) {
                return world::exactPlanePosition(extents[owner].cornersMeters[(index + offset) % 4]);
            };
            const auto origin = corner(1);
            const auto area = world::faceCrossProduct(world::faceDifference(corner(2), origin),
                                                      world::faceDifference(corner(3), origin));
            surface.normal = scaleVector(world::unitFaceNormal(area),
                                         -world::faceDotProduct(area, world::faceDifference(corner(0), origin)).sign());
        }
        const auto resolution = velocityResolution(extents[owner], mesh.velocities[owner]);
        const auto normal = surface.normal;
        uncertainty +=
            computeDotProduct(resolution, Vector3Double{std::abs(normal.coordinateX), std::abs(normal.coordinateY),
                                                        std::abs(normal.coordinateZ)});
    }
    bool sliding = false;
    for (const auto& row : patch.rows) {
        if (std::abs(normalRate(patch.contact, row, mesh.velocities)) > uncertainty) {
            return std::nullopt;
        }
        Vector3Double relative{};
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto& velocity = mesh.velocities[surface.owners[side]][corner];
                const auto weight = computeDotProduct(row[side][corner], surface.normal);
                relative = addVectors(relative, scaleVector(velocity, weight));
            }
        }
        sliding |= computeVectorLength(projectOntoTangentPlane(relative, surface.normal)) > uncertainty;
    }
    return sliding ? std::optional{surface} : std::nullopt;
}

// A planar sliding patch on straight paths can translate normally. Independent
// rotations and slip would open a quadratic gap even with a common initial rate.
// Project only the normal drift in the local P1 mass metric.
void projectDrift(const SlidingSurface& surface, std::span<const double> masses, ContactConstraint& drift) {
    const auto normal = surface.normal;
    std::array<double, 2> sums{};
    double numerator = 0, denominator = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner != surface.oppositeCorners[side]) {
                sums[side] += computeDotProduct(normal, drift[side][corner]);
            }
        }
        const double mass = masses[surface.owners[side]];
        numerator += mass * sums[side];
        denominator += 3 * mass;
    }
    const auto speed = numerator / denominator;
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& current = drift[side][corner];
            if (corner == surface.oppositeCorners[side]) {
                current = addVectors(current, scaleVector(normal, (sums[side] - 3 * speed) / 2));
            } else {
                current = addVectors(projectOntoTangentPlane(current, normal), scaleVector(normal, speed));
            }
        }
    }
}
} // namespace

std::expected<void, MotionError> constrainMotionKick(const MotionStage& start, const MotionStage& middle,
                                                     double durationSeconds, std::span<CornerVectors> finalVelocities,
                                                     std::span<CornerVectors> averageVelocities,
                                                     std::span<MotionWork> work, std::stop_token cancellation) try {
    const auto count = start.mesh.nodes.size();
    if (!start.matter || !start.matter->fields || !middle.gravity.mechanics.field || !start.gravity.mechanics.field ||
        count != work.size() || count != finalVelocities.size() || count != averageVelocities.size() ||
        !(durationSeconds > 0) || !std::isfinite(durationSeconds)) {
        return std::unexpected(MotionError{"invalid contact kick inputs"});
    }
    const auto& masses = start.gravity.mechanics.field->massesKilograms;
    const auto patches = closedContacts(start.matter, start.mesh, {}, {}, cancellation);
    if (!patches) {
        return std::unexpected(patches.error());
    }
    if (patches->empty()) {
        return {};
    }
    std::vector<std::size_t> incidence(count);
    for (const auto& patch : *patches) {
        ++incidence[patch.contact.firstPoint];
        ++incidence[patch.contact.secondPoint];
    }
    std::optional<MotionForces> free;
    for (const auto& patch : *patches) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"sliding contact cancelled"});
        }
        const auto surface = slidingSurface(start, patch, incidence);
        if (!surface) {
            continue;
        }
        if (!free) {
            auto computed = motionForces(middle.mesh, middle.material, middle.gravity);
            if (!computed) {
                return std::unexpected(computed.error());
            }
            free = std::move(*computed);
        }
        ContactConstraint velocities, drift;
        for (std::size_t side = 0; side < 2; ++side) {
            const auto owner = surface->owners[side];
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto initial = start.mesh.velocities[owner][corner];
                const auto change =
                    scaleVector(free->accelerationMetersPerSecondSquared[owner][corner], durationSeconds);
                velocities[side][corner] = addVectors(initial, change);
                drift[side][corner] = addVectors(initial, scaleVector(change, 0.5));
            }
        }
        projectDrift(*surface, masses, drift);
        const auto impulse =
            slidingImpulse(*surface, start.matter->fields->extents, masses, durationSeconds, drift, velocities);
        if (!impulse) {
            return std::unexpected(impulse.error());
        }
        if (!*impulse) {
            continue;
        }
        for (std::size_t side = 0; side < 2; ++side) {
            const auto owner = surface->owners[side];
            finalVelocities[owner] = velocities[side];
            averageVelocities[owner] = drift[side];
            work[owner].pressureImpulseKilogramMetersPerSecond = scaleVector(**impulse, side == 0 ? -1 : 1);
        }
    }
    return {};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for sliding contact"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"sliding contact storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
