#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "solar-calendar/schema/MeanSolarCalendarReading.hpp"

namespace derivean::simulation::astronomy {

// East-positive longitude. Day 1 contains the epoch at Greenwich mean solar noon.
[[nodiscard]] MeanSolarCalendarReading computeMeanSolarCalendar(const DoubleDoubleValue& elapsedMeanSolarDays,
                                                                double longitudeDegrees = 0.0) noexcept;

} // namespace derivean::simulation::astronomy
