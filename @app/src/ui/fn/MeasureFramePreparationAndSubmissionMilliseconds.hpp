#pragma once

#include <chrono>

namespace derivean::application::ui {

inline double measureFramePreparationAndSubmissionMilliseconds(
    std::chrono::steady_clock::time_point framePreparationStartTime
) noexcept {
    return std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - framePreparationStartTime
    ).count();
}

} // namespace derivean::application::ui
