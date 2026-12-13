#pragma once

#include <format>
#include <string>

namespace derivean::application::ui {

inline std::string formatGravity(double metersPerSecondSquared) {
    return std::format("{:.6g} m/s²", metersPerSecondSquared);
}

inline std::string formatPressure(double pascals) {
    if (pascals == 0. || pascals >= 1.e9) {
        return std::format("{:.6g} GPa", pascals / 1.e9);
    }
    if (pascals >= 1.e6) {
        return std::format("{:.6g} MPa", pascals / 1.e6);
    }
    if (pascals >= 1.e3) {
        return std::format("{:.6g} kPa", pascals / 1.e3);
    }
    return std::format("{:.6g} Pa", pascals);
}

} // namespace derivean::application::ui
