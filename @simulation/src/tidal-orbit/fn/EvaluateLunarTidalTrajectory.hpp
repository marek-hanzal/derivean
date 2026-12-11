#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "tidal-orbit/schema/LunarTidalTrajectory.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] LunarTidalTrajectory evaluateLunarTidalTrajectory(const DoubleDoubleValue& referenceLunarMeanMotion,
                                                                const DoubleDoubleValue& beginningDistanceRoot,
                                                                const DoubleDoubleValue& endingDistanceRoot,
                                                                const DoubleDoubleValue& floorDurationSeconds,
                                                                const DoubleDoubleValue& varyingDurationSeconds,
                                                                bool backwards) noexcept;

} // namespace derivean::simulation::astronomy
