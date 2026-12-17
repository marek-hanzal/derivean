#pragma once

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "tidal-orbit/schema/LunarTidalTrajectory.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] LunarTidalTrajectory evaluateLunarTidalTrajectory(
    const DoubleDoubleValue& referenceLunarMeanMotion, const DoubleDoubleValue& beginningDistanceRoot,
    const DoubleDoubleValue& endingDistanceRoot, const DoubleDoubleValue& floorDurationSeconds,
    const DoubleDoubleValue& varyingDurationSeconds, bool backwards,
    const DoubleDoubleValue& lockedDurationSeconds = makeDoubleDouble(0.0)) noexcept;

} // namespace derivean::simulation::astronomy
