#pragma once

#include "astronomy/type/DoubleDoubleValue.hpp"

#include <string>

namespace derivean::application::ui {

std::string formatLocalGameClock(
    const simulation::astronomy::DoubleDoubleValue& elapsedMeanSolarDays,
    double longitudeDegrees
);

} // namespace derivean::application::ui
