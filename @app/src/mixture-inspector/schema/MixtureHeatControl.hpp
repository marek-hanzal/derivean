#pragma once

namespace derivean::application::ui {

struct MixtureHeatControl {
    enum class Action { Reset, Remove };
    Action action;
    double removalJoules = 0.0;
};

} // namespace derivean::application::ui
