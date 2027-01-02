#pragma once

#include <string>

namespace derivean::application::ui {

struct PerformanceOverlayLines {
    std::string performanceLine;
    std::string rendererLine;
    std::string pacingLine;
    std::string profilerLine;
    std::string zonesLine;
    std::string contextLine;

    bool operator==(const PerformanceOverlayLines&) const = default;
};

} // namespace derivean::application::ui
