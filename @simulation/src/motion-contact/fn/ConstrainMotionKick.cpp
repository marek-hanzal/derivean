#include "motion-contact/fn/ConstrainMotionKick.hpp"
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
