#pragma once
#include "motion-graph/schema/MotionHistory.hpp"
#include "motion-graph/schema/MotionTrial.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<void, std::string> recordMotion(MotionHistory& history, const time::PhysicalInterval& root,
                                                            const gravity::GravityMechanics& start,
                                                            const MotionTrial& trial);
} // namespace derivean::simulation::motion
