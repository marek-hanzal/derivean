#pragma once
#include "motion-balance-integral/schema/OwnerMotion.hpp"
#include "motion-balance/schema/EnergyAccounting.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion::detail {
[[nodiscard]] std::expected<void, std::string> recordEnergy(EnergyAccounting& accounting, const OwnerMotion& start,
                                                            const OwnerMotion& end, double initialInternalJoules,
                                                            double finalInternalJoules, const MotionWork& work);
[[nodiscard]] std::expected<void, std::string> checkEnergy(MotionBalance& result, const EnergyAccounting& accounting,
                                                           const world::EndpointSum& kineticEnergyChange,
                                                           double initialPotentialJoules, double finalPotentialJoules);
} // namespace derivean::simulation::motion::detail
