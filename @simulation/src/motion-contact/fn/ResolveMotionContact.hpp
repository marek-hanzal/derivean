#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/schema/MotionContact.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
// A positive time can use the current position only after proving the collision and its spatial resolution.
[[nodiscard]] std::expected<bool, MotionError> withinMotionContactResolution(
    const world::MatterView& start, const MotionContact& contact, std::span<const world::MaterialVolume> trajectoryEnd,
    bool sameComponent = false);

// Supply the validated impact geometry, or the start and full predictor for an unresolved displacement.
[[nodiscard]] std::expected<void, MotionError> resolveMotionContacts(
    const world::MatterView& atContact, std::span<const MotionContact> contacts, const MotionMesh& mesh,
    std::span<const double> massesKilograms, std::span<CornerVectors> velocitiesMetersPerSecond,
    std::span<MotionWork> work, std::span<const world::MaterialVolume> trajectoryEnd = {},
    std::stop_token cancellation = {});

// A resting interface may need a compressive reaction over the drift. The caller integrates
// the corrected average velocities into the endpoint and recomputes work and impulse from them.
[[nodiscard]] std::expected<void, MotionError> constrainMotionDrift(
    const world::MatterView& atContact, std::span<const MotionContact> contacts, const MotionMesh& mesh,
    std::span<const double> massesKilograms, std::span<CornerVectors> averageVelocitiesMetersPerSecond,
    std::stop_token cancellation = {});

[[nodiscard]] inline std::expected<void, MotionError> resolveMotionContact(
    const world::MatterView& atContact, const MotionContact& contact, const MotionMesh& mesh,
    std::span<const double> massesKilograms, std::span<CornerVectors> velocitiesMetersPerSecond,
    std::span<MotionWork> work, std::span<const world::MaterialVolume> trajectoryEnd = {},
    std::stop_token cancellation = {}) {
    return resolveMotionContacts(atContact, {&contact, 1}, mesh, massesKilograms, velocitiesMetersPerSecond, work,
                                 trajectoryEnd, cancellation);
}
} // namespace derivean::simulation::motion
