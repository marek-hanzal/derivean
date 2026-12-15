#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionContact.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] bool opensInPredictor(const MotionContact& contact, std::span<const world::MaterialVolume> predictor);

// An empty witness means exact contact at the rounded endpoint. Otherwise retain the upper trajectory as proof.
[[nodiscard]] std::expected<bool, MotionError> endpointContact(const MotionStage& start, std::uint64_t revision,
                                                               double seconds, MaterialProvider material,
                                                               std::stop_token cancellation,
                                                               std::vector<world::MaterialVolume>& volumes,
                                                               std::vector<MotionContact>& contacts,
                                                               std::vector<world::MaterialVolume>& witness);
} // namespace derivean::simulation::motion
