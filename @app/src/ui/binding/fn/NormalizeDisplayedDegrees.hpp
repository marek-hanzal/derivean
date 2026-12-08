#pragma once

#include <cmath>

namespace derivean::application::ui {

inline double normalizeDisplayedDegrees(double angleDegrees, double halfDisplayStepDegrees) noexcept {
    return (std::abs(angleDegrees) < halfDisplayStepDegrees) ? 0.0 : angleDegrees;
}

} // namespace derivean::application::ui
