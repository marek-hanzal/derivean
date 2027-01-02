#pragma once

#include <string>

namespace derivean::application::ui {

struct PerformanceOverlayLines {
    std::string performanceLine;
    std::string rendererLine;
    std::string contextLine;
    std::string pacingLine;

    bool operator==(const PerformanceOverlayLines&) const = default;
};

} // namespace derivean::application::ui
