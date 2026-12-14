#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "motion-balance-integral/schema/OwnerMotion.hpp"
#include "motion-balance/schema/MomentumAccounting.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion::detail {
[[nodiscard]] std::expected<void, std::string> recordMomentum(MomentumAccounting& accounting,
                                                              const world::MaterialFields& start,
                                                              const world::MaterialFields& end, std::uint32_t point,
                                                              const OwnerMotion& initial, const OwnerMotion& final,
                                                              const MotionWork& work, double durationSeconds);
[[nodiscard]] std::expected<void, std::string> checkMomentum(MotionBalance& result,
                                                             const MomentumAccounting& accounting,
                                                             world::Vector3Double originMeters);
} // namespace derivean::simulation::motion::detail
