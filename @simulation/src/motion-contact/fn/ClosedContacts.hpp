#pragma once
#include "motion-contact/schema/ContactPatch.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
[[nodiscard]] bool validContactMesh(const world::MatterView& atContact, const MotionMesh& mesh,
                                    std::span<const double> masses, std::span<const CornerVectors> velocities);

// Closed supports also include initially resting contacts that another impulse may activate.
[[nodiscard]] std::expected<std::vector<ContactPatch>, MotionError> closedContacts(
    const world::MatterView& matter, const MotionMesh& mesh, std::span<const MotionContact> impacts,
    std::span<const world::MaterialVolume> trajectoryEnd, std::stop_token cancellation);
[[nodiscard]] double normalRateResolution(const MotionContact& contact, const ContactConstraint& constraint,
                                          std::span<const world::MaterialVolume> extents,
                                          std::span<const CornerVectors> velocities);
[[nodiscard]] double normalRate(const MotionContact& contact, const ContactConstraint& constraint,
                                std::span<const CornerVectors> rates);
[[nodiscard]] std::expected<std::vector<CornerVectors>, MotionError> contactResponse(
    const MotionContact& contact, const ContactConstraint& constraint, const MotionMesh& mesh,
    std::span<const double> massesKilograms);
} // namespace derivean::simulation::motion
