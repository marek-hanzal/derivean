#include "motion-contact/fn/ConstrainMotionKick.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/SlidingImpulse.hpp"
#include "motion-contact/fn/SlidingSurfaces.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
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

    auto surfaces = slidingSurfaces(start, cancellation);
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
        ContactConstraint velocities, drift;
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
        projectDrift(surface, masses, drift);
        const auto impulse =
            slidingImpulse(surface, start.matter->fields->extents, masses, durationSeconds, drift, velocities);
        if (!impulse) {
            return std::unexpected(impulse.error());
        }
        if (!*impulse) {
            continue;
        }
        for (std::size_t side = 0; side < 2; ++side) {
            const auto owner = surface.owners[side];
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
