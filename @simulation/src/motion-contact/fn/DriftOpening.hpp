#pragma once
#include "motion-contact/fn/ClosedContacts.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] double driftReactionSpacing(const MotionMesh& mesh, const MotionContact& contact,
                                          const ContactConstraint& row, std::span<const CornerVectors> acceleration,
                                          double seconds);

// Least normal acceleration represented by a resting vertex-face chord.
[[nodiscard]] double driftOpening(const MotionStage& start, const MotionContact& contact, const ContactConstraint& row,
                                  std::span<const CornerVectors> acceleration, double durationSeconds);
} // namespace derivean::simulation::motion
