#pragma once

namespace derivean::application::orbit {

struct DesktopTimeControl {
    enum class Action { Live, Pause, Stop, Jump };

    Action action;
    double durationSeconds = 0.0;
};

} // namespace derivean::application::orbit
