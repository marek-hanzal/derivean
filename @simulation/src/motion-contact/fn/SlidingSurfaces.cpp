#include "motion-contact/fn/SlidingSurfaces.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "motion-contact/fn/ConstrainMotionPredictor.hpp"
#include "motion-contact/fn/OpeningFace.hpp"
#include "motion-contact/fn/RepresentSection.hpp"
#include "motion-contact/fn/SlidingTurn.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;

std::optional<SlidingSurface> slidingSurface(const MotionStage& start, const ContactPatch& patch,
                                             std::span<const std::size_t> incidence, double durationSeconds,
                                             std::span<CornerVectors> predictor) {
    if (patch.rows.size() < 2) {
        return std::nullopt;
    }
    const auto& mesh = start.mesh;
    const auto& extents = start.matter->fields->extents;
    SlidingSurface surface{{patch.contact.firstPoint, patch.contact.secondPoint}, {}, {}};
    std::array<Vector3Double, 2> resolution{};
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
        if (side == 0 && patch.rows.size() > 3) {
            const auto corner = [&](std::size_t offset) {
                return world::exactPlanePosition(extents[owner].cornersMeters[(index + offset) % 4]);
            };
            const auto origin = corner(1);
            const auto area = world::faceCrossProduct(world::faceDifference(corner(2), origin),
                                                      world::faceDifference(corner(3), origin));
            surface.normal = scaleVector(world::unitFaceNormal(area),
                                         -world::faceDotProduct(area, world::faceDifference(corner(0), origin)).sign());
        }
        resolution[side] = velocityResolution(extents[owner], mesh.velocities[owner]);
    }
    const auto reduced = patch.rows.size() <= 3;
    if (reduced && !continueOpeningEdge(patch, surface, extents, mesh.velocities)) {
        return std::nullopt;
    }
    double uncertainty = 0;
    for (const auto& bound : resolution) {
        const auto normal = surface.normal;
        uncertainty +=
            computeDotProduct(bound, Vector3Double{std::abs(normal.coordinateX), std::abs(normal.coordinateY),
                                                   std::abs(normal.coordinateZ)});
    }
    Vector3Double slip{};
    if (reduced) {
        if (std::abs(surface.opening->normalSpeedMetersPerSecond) <= uncertainty ||
            (surface.secondOpening && std::abs(surface.secondOpening->normalSpeedMetersPerSecond) <= uncertainty)) {
            return std::nullopt;
        }
    } else {
        surface.opening = openingFace(patch, surface, mesh.velocities, uncertainty);
        if (!surface.opening) {
            if (const auto point = openingPoint(patch, surface, mesh.velocities, uncertainty)) {
                surface.opening = point->front();
                surface.secondOpening = point->back();
            }
        }
    }
    for (const auto& row : patch.rows) {
        if ((reduced || !surface.opening) && std::abs(normalRate(patch.contact, row, mesh.velocities)) > uncertainty) {
            return std::nullopt;
        }
        const auto reference = mesh.velocities[surface.owners.front()].front();
        Vector3Double relative{};
        for (std::size_t side = 0; side < 2; ++side) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto& velocity = mesh.velocities[surface.owners[side]][corner];
                const auto weight = computeDotProduct(row[side][corner], surface.normal);
                relative = addVectors(relative, scaleVector(subtractVectors(velocity, reference), weight));
            }
        }
        const auto projected = projectOntoTangentPlane(relative, surface.normal);
        if (computeVectorLength(projected) > computeVectorLength(slip)) {
            slip = projected;
        }
    }
    if (computeVectorLength(slip) <= uncertainty) {
        return std::nullopt;
    }
    if (!surface.opening && !setSlidingTurn(start, surface, slip, uncertainty, durationSeconds)) {
        if (!predictor.empty()) {
            constrainTurningPredictor(start, surface, predictor, 0.5 * durationSeconds, uncertainty);
            return std::nullopt;
        }
        surface.transportInitialReaction = true;
    }
    if (!predictor.empty() && surface.turn && surface.turn->spin) {
        constrainTurningPredictor(start, surface, predictor, 0.5 * durationSeconds, uncertainty);
    }
    return surface;
}

} // namespace

bool completeSlidingStage(const MotionStage& stage) {
    const auto& gravity = stage.gravity.mechanics;
    const auto count = stage.mesh.nodes.size();
    return gravity.field && gravity.field->fields && stage.matter && gravity.field->fields == stage.matter->fields &&
           validContactMesh(stage.matter, stage.mesh, gravity.field->massesKilograms, stage.mesh.velocities) &&
           count == stage.mesh.neighbors.size() && count == gravity.volumes.size() &&
           count == stage.gravity.cornerForcesNewtons.size() && count == stage.material.states.size();
}

// A planar sliding patch on straight paths can translate normally. Independent
// rotations and slip would open a quadratic gap even with a common initial rate.
// Project only the normal drift in the local P1 mass metric.
void projectDrift(const SlidingSurface& surface, std::span<const double> masses, ContactConstraint& drift) {
    const auto normal = surface.normal;
    if (surface.turn) {
        projectTurningDrift(surface, {masses[surface.owners[0]], masses[surface.owners[1]]}, drift, false);
        return;
    }
    const auto offset = [&](std::size_t side, std::size_t corner) {
        for (const auto& tip : {surface.opening, surface.secondOpening}) {
            if (tip && tip->side == side && tip->corner == corner) {
                return tip->normalSpeedMetersPerSecond;
            }
        }
        return 0.;
    };
    const auto reference = drift.front().front();
    std::array<double, 2> sums{};
    double numerator = 0, denominator = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner != surface.oppositeCorners[side]) {
                sums[side] +=
                    computeDotProduct(normal, subtractVectors(drift[side][corner], reference)) - offset(side, corner);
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
                current = addVectors(
                    projectOntoTangentPlane(current, normal),
                    scaleVector(normal, speed + computeDotProduct(reference, normal) + offset(side, corner)));
            }
        }
    }
}

std::expected<std::vector<SlidingSurface>, MotionError> slidingSurfaces(const MotionStage& start,
                                                                        std::stop_token cancellation,
                                                                        double durationSeconds,
                                                                        std::span<CornerVectors> predictor) {
    if (cancellation.stop_requested() || !completeSlidingStage(start)) {
        return std::unexpected(MotionError{"invalid or cancelled sliding contact"});
    }
    std::vector<SlidingSurface> surfaces;
    const auto count = start.mesh.nodes.size();
    const auto patches = closedContacts(start.matter, start.mesh, {}, {}, cancellation);
    if (!patches) {
        return std::unexpected(patches.error());
    }
    if (patches->empty()) {
        return surfaces;
    }
    std::vector<std::size_t> incidence(count);
    for (const auto& patch : *patches) {
        ++incidence[patch.contact.firstPoint];
        ++incidence[patch.contact.secondPoint];
    }
    std::optional<MotionForces> unconstrained;
    for (const auto& patch : *patches) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"sliding contact cancelled"});
        }
        const auto surface = slidingSurface(start, patch, incidence, durationSeconds, predictor);
        if (!surface) {
            continue;
        }

        if (!unconstrained) {
            auto forces = motionForces(start.mesh, start.material, start.gravity);
            if (!forces) {
                return std::unexpected(forces.error());
            }
            unconstrained = std::move(*forces);
        }
        if (std::ranges::any_of(patch.rows, [&](const auto& row) {
                if (loadsOpeningCorner(*surface, row)) {
                    return false;
                }
                return normalRate(patch.contact, row, unconstrained->accelerationMetersPerSecondSquared) < 0;
            })) {
            surfaces.push_back(*surface);
        }
    }
    return surfaces;
}

std::expected<void, MotionError> constrainMotionPredictor(const MotionStage& start, std::span<CornerVectors> rates,
                                                          std::stop_token cancellation,
                                                          double halfDurationSeconds) try {
    if (rates.size() != start.mesh.nodes.size() || !(halfDurationSeconds > 0) || !std::isfinite(halfDurationSeconds)) {
        return std::unexpected(MotionError{"invalid sliding predictor size"});
    }
    auto surfaces = slidingSurfaces(start, cancellation, 2 * halfDurationSeconds, rates);
    if (!surfaces) {
        return std::unexpected(surfaces.error());
    }
    for (const auto& surface : *surfaces) {
        const auto [first, second] = surface.owners;
        ContactConstraint drift{rates[first], rates[second]};
        projectDrift(surface, start.gravity.mechanics.field->massesKilograms, drift);
        preserveOpeningVolume(surface, start.matter->fields->extents, {rates[first], rates[second]}, drift);
        representSection(surface, start.matter->fields->extents, halfDurationSeconds, drift);
        rates[first] = drift[0];
        rates[second] = drift[1];
    }
    return {};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for sliding contact"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"sliding contact storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
