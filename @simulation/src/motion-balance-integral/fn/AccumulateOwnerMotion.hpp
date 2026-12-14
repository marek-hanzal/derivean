#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "motion-balance-integral/schema/MotionIntegralSums.hpp"
#include "motion-balance-integral/schema/OwnerMotion.hpp"
#include "motion-balance/schema/MotionIntegral.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion::detail {
[[nodiscard]] bool accumulateOwnerMotion(MotionIntegralSums& sums, const OwnerMotion& owner,
                                         const world::MaterialVolume& extent, world::Vector3Double momentum,
                                         world::Vector3Double originMeters, double sign);
[[nodiscard]] std::expected<MotionIntegral, std::string> finishMotionIntegral(const MotionIntegralSums& sums);
} // namespace derivean::simulation::motion::detail
