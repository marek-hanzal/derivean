#pragma once

#include <string>

namespace derivean::application::ui {

struct DeepTimeProgressEstimateDisplay {
    bool visible = false;
    bool completed = false;
    bool warmingUp = false;
    bool hasRemainingEstimate = false;
    double completionPercentage = 0.0;
    double displayedRemainingSeconds = 0.0;
    std::string labelText;
};

} // namespace derivean::application::ui
