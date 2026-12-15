#include "motion-contact/fn/ConstrainMotionKick.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/OpeningFace.hpp"
#include "motion-contact/fn/ProjectSlidingDrift.hpp"
#include "motion-contact/fn/RepresentSection.hpp"
#include "motion-contact/fn/SlidingImpulse.hpp"
#include "motion-contact/fn/SlidingSurfaces.hpp"
#include "motion-contact/fn/SpinningSection.hpp"
#include "motion-contact/fn/TransportReaction.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include <algorithm>
#include <limits>
#include <new>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
bool converged(const ContactConstraint& drift, const ContactConstraint& projected) {
    double maximum = 0, error = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto current = drift[side][corner], next = projected[side][corner];
            if (!world::finitePosition(next)) {
                return false;
            }
            maximum = std::max(maximum, computeVectorLength(current));
            error = std::max(error, computeVectorLength(subtractVectors(current, next)));
        }
    }
    return error <= 512 * std::numeric_limits<double>::epsilon() * maximum;
}

// A contact projection can preserve all integrated moments while moving individual corners
// too far. See motion-contact-reaction.md. For each velocity impulse the difference between
// its mean-rate coefficient and 1/2 is at most 1/2. Every inverse mass entry is at most 16/m.
bool boundedSlidingDrift(const MotionStage& start, const MotionStage& middle, std::size_t owner, double seconds,
                         double contactImpulse, const CornerVectors& velocities, const CornerVectors& drift,
                         const CornerVectors* unplaced) {
    double load = 0;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        // The opposite pressure load has magnitude p A / 3. Count all face tractions before cancellation.
        load += 3 * computeVectorLength(middle.forces.pressureNewtons[owner][corner]) +
                computeVectorLength(middle.gravity.cornerForcesNewtons[owner][corner]);
    }
    const double mass = start.gravity.mechanics.field->massesKilograms[owner];
    const double speedAllowance = 8 * ((contactImpulse + seconds * load) / mass);
    const auto& volume = start.matter->fields->extents[owner];
    const auto bounds = volumeBounds(volume);
    const auto extent = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
    constexpr double rounding = 512 * std::numeric_limits<double>::epsilon();
    for (std::size_t corner = 0; corner < 4; ++corner) {
        for (auto axis : world::coordinateAxes) {
            const double initial = start.mesh.velocities[owner][corner].*axis;
            const double final = velocities[corner].*axis;
            const double mean = std::midpoint(initial, final);
            const double limit = speedAllowance + rounding * std::max(std::abs(initial), std::abs(final));
            // No position rounding belongs in the moment solve, even on an arbitrarily short step.
            if (unplaced && !(std::abs((*unplaced)[corner].*axis - mean) <= limit)) {
                return false;
            }
            const double reference = seconds * mean;
            const double motion = seconds * (drift[corner].*axis);
            const double allowance = seconds * limit + rounding * (extent.*axis);
            // Bound the increment *before* adding the origin. Monotonic rounding then bounds
            // the stored endpoint too, without letting a distant origin enlarge the allowance.
            if (!std::isfinite(allowance) || !(std::abs(motion - reference) <= allowance)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace
std::expected<void, MotionError> constrainMotionKick(const MotionStage& start, const MotionStage& middle,
                                                     double durationSeconds, std::span<CornerVectors> finalVelocities,
                                                     std::span<CornerVectors> averageVelocities,
                                                     std::span<MotionWork> work, std::stop_token cancellation) try {
    const auto count = start.mesh.nodes.size();
    if (!start.gravity.mechanics.field || !completeSlidingStage(middle) || middle.mesh.nodes.size() != count ||
        count != work.size() || count != finalVelocities.size() || count != averageVelocities.size() ||
        !(durationSeconds > 0) || !std::isfinite(durationSeconds)) {
        return std::unexpected(MotionError{"invalid contact kick inputs"});
    }
    const auto& masses = start.gravity.mechanics.field->massesKilograms;

    auto surfaces = slidingSurfaces(start, cancellation, durationSeconds);
    if (!surfaces) {
        return std::unexpected(surfaces.error());
    }
    std::optional<MotionForces> unconstrained;
    for (const auto& surface : *surfaces) {
        if (std::ranges::any_of(surface.owners, [&](auto owner) {
                return std::ranges::any_of(middle.mesh.neighbors[owner], [](auto other) {
                    return other.has_value();
                });
            })) {
            continue;
        }
        if (!unconstrained) {
            auto computed = motionForces(middle.mesh, middle.material, middle.gravity);
            if (!computed) {
                return std::unexpected(computed.error());
            }
            unconstrained = std::move(*computed);
        }
        if (surface.transportInitialReaction) {
            auto carried = transportReaction(start, middle, *unconstrained, surface, durationSeconds, finalVelocities,
                                             averageVelocities, work);
            if (!carried) {
                return carried;
            }
            continue;
        }
        ContactConstraint velocities, drift;
        const ContactConstraint initialRates{start.mesh.velocities[surface.owners[0]],
                                             start.mesh.velocities[surface.owners[1]]};
        for (std::size_t side = 0; side < 2; ++side) {
            const auto owner = surface.owners[side];
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto initial = start.mesh.velocities[owner][corner];
                const auto change =
                    scaleVector(unconstrained->accelerationMetersPerSecondSquared[owner][corner], durationSeconds);
                velocities[side][corner] = addVectors(initial, change);
                drift[side][corner] = addVectors(initial, scaleVector(change, 0.5));
            }
        }
        const auto freeDrift = drift;
        const bool spinning = surface.turn && surface.turn->spin;
        ContactConstraint midpoint{};
        if (spinning) {
            placeSpinningSection(start, surface, durationSeconds, drift, midpoint);
        } else {
            projectDrift(surface, masses, drift);
        }
        const auto& extents = start.matter->fields->extents;
        const bool coupled = !spinning && representSection(surface, extents, durationSeconds, drift);
        auto predicted = initialRates;
        projectDrift(surface, masses, predicted);
        if (!spinning) {
            representSection(surface, extents, durationSeconds * 0.5, predicted);
        }
        preserveOpeningVolume(surface, extents, initialRates, predicted);
        const auto freeVelocities = velocities;
        for (unsigned iteration = 0;; ++iteration) {
            if (cancellation.stop_requested()) {
                return std::unexpected(MotionError{"sliding contact cancelled"});
            }
            velocities = freeVelocities;
            const auto impulse = slidingImpulse(surface, start.matter->fields->extents, masses, durationSeconds, drift,
                                                velocities, spinning ? &midpoint : nullptr);
            if (!impulse) {
                return std::unexpected(impulse.error());
            }
            if (!*impulse) {
                if (spinning || coupled) {
                    return std::unexpected(MotionError{.reason = "rotating support not representable",
                                                       .point = surface.owners.front(),
                                                       .shorterStepMayHelp = true});
                }
                break;
            }
            if (**impulse == world::Vector3Double{}) {
                // Both owners have private nodes. Drop any earlier normal reaction
                // and let the continuous search check the unprojected chord.
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto owner = surface.owners[side];
                    finalVelocities[owner] = freeVelocities[side];
                    averageVelocities[owner] = freeDrift[side];
                    work[owner].pressureImpulseKilogramMetersPerSecond = {};
                }
                break;
            }
            std::optional<ContactConstraint> projected;
            auto nextMidpoint = midpoint;
            if (spinning) {
                projected = initialRates;
                for (std::size_t side = 0; side < 2; ++side) {
                    for (std::size_t corner = 0; corner < 4; ++corner) {
                        (*projected)[side][corner] =
                            scaleVector(addVectors(velocities[side][corner], initialRates[side][corner]), 0.5);
                    }
                }
                placeSpinningSection(start, surface, durationSeconds, *projected, nextMidpoint);
                preserveSectionWork(surface, extents, durationSeconds, initialRates, velocities, *projected);
            } else {
                projected = projectSlidingDrift(surface, masses, initialRates, freeVelocities, velocities, predicted);
            }
            if (!projected || iteration == 16) {
                return std::unexpected(MotionError{.reason = "sliding motion projection did not converge",
                                                   .point = surface.owners.front(),
                                                   .shorterStepMayHelp = true});
            }
            const auto unplaced = *projected;
            if (coupled) {
                preserveSectionWork(surface, extents, durationSeconds, initialRates, velocities, *projected);
            }
            if (!converged(drift, *projected) || (spinning && !converged(midpoint, nextMidpoint))) {
                midpoint = nextMidpoint;
                drift = *projected;
                continue;
            }
            if (spinning && !clearSpinningPath(start, surface, durationSeconds, drift, midpoint)) {
                return std::unexpected(MotionError{.reason = "rotating support crossed between samples",
                                                   .point = surface.owners.front(),
                                                   .shorterStepMayHelp = true});
            }
            const double contactImpulse = computeVectorLength(**impulse);
            for (std::size_t side = 0; side < 2; ++side) {
                const auto owner = surface.owners[side];
                if (!boundedSlidingDrift(start, middle, owner, durationSeconds, contactImpulse, velocities[side],
                                         drift[side], spinning ? nullptr : &unplaced[side])) {
                    return std::unexpected(MotionError{.reason = "sliding drift exceeds corner impulse bound",
                                                       .point = owner,
                                                       .shorterStepMayHelp = true});
                }
            }
            for (std::size_t side = 0; side < 2; ++side) {
                const auto owner = surface.owners[side];
                finalVelocities[owner] = velocities[side];
                averageVelocities[owner] = drift[side];
                work[owner].pressureImpulseKilogramMetersPerSecond = scaleVector(**impulse, side == 0 ? -1 : 1);
            }
            break;
        }
    }
    return {};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for sliding contact"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"sliding contact storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
