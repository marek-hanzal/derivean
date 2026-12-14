#pragma once
#include "planet-motion/schema/MotionContact.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <optional>
#include <span>
#include <stop_token>
#include <vector>

namespace derivean::simulation::motion {
// Linear trajectories. Exclude persistent conforming interfaces and separating contacts.
// Component labels follow point order. A common label alone does not imply a shared face.
[[nodiscard]] std::expected<std::optional<MotionContact>, MotionError> firstMotionContact(
    const world::MatterView& start, std::span<const world::MaterialVolume> end, std::span<const std::size_t> components,
    std::stop_token cancellation = {});

// Every pair at the earliest instant of this sweep. An empty set denotes a free trajectory.
[[nodiscard]] std::expected<std::vector<MotionContact>, MotionError> firstMotionContacts(
    const world::MatterView& start, std::span<const world::MaterialVolume> end, std::span<const std::size_t> components,
    std::stop_token cancellation = {});
} // namespace derivean::simulation::motion
