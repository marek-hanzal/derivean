#pragma once

#include "double-double/fn/DoubleDoubleOperations.hpp"
#include "double-double/schema/DoubleDouble.hpp"
#include "tidal-orbit/schema/LunarTidalTrajectory.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] LunarTidalTrajectory evaluateLunarTidalTrajectory(
    const doubleDouble::DoubleDoubleValue& referenceLunarMeanMotion,
    const doubleDouble::DoubleDoubleValue& beginningDistanceRoot,
    const doubleDouble::DoubleDoubleValue& endingDistanceRoot,
    const doubleDouble::DoubleDoubleValue& floorDurationSeconds,
    const doubleDouble::DoubleDoubleValue& varyingDurationSeconds, bool backwards,
    const doubleDouble::DoubleDoubleValue& lockedDurationSeconds = doubleDouble::makeDoubleDouble(0.0)) noexcept;

} // namespace derivean::simulation::astronomy
