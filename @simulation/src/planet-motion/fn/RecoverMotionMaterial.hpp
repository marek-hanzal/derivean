#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"
#include <expected>
#include <stop_token>

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionMaterial, MotionError> recoverMotionMaterial(const world::MaterialFields& fields,
                                                                               std::stop_token cancellation = {});
using MaterialProvider = decltype(&recoverMotionMaterial);
} // namespace derivean::simulation::motion
