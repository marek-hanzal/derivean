#pragma once

#include <algorithm>
#include <format>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline std::string formatPercent(double fraction) {
    return std::format("{:.2f}%", std::clamp(fraction, 0.0, 1.0) * 100.0);
}

[[nodiscard]] inline std::string formatAtmosphericPressure(double pressurePascals) {
    if (!(pressurePascals > 0.0)) {
        return "Vacuum";
    }
    if (pressurePascals >= 1.0e4) {
        return std::format("{:.2f} bar", pressurePascals * 1.0e-5);
    }
    if (pressurePascals >= 100.0) {
        return std::format("{:.2f} kPa", pressurePascals * 1.0e-3);
    }
    return std::format("{:.2f} Pa", pressurePascals);
}

[[nodiscard]] inline std::string formatMaterialPressure(double pressurePascals) {
    if (pressurePascals >= 1.0e8) {
        return std::format("{:.3f} GPa", pressurePascals * 1.0e-9);
    }
    if (pressurePascals >= 1.0e6) {
        return std::format("{:.2f} MPa", pressurePascals * 1.0e-6);
    }
    return formatAtmosphericPressure(pressurePascals);
}

} // namespace derivean::application::ui
