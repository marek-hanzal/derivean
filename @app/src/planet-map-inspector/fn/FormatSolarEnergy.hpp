#pragma once

#include <format>
#include <string>

namespace derivean::application::ui {

// Significant figures preserve the distinction between a dim terminator cell and darkness.
[[nodiscard]] inline std::string formatSolarEnergy(double joulesPerSquareMeter) {
    if (joulesPerSquareMeter >= 1.0e6) {
        return std::format("{:.5g} MJ/m²", joulesPerSquareMeter / 1.0e6);
    }
    if (joulesPerSquareMeter >= 1.0e3) {
        return std::format("{:.5g} kJ/m²", joulesPerSquareMeter / 1.0e3);
    }
    return std::format("{:.5g} J/m²", joulesPerSquareMeter);
}

} // namespace derivean::application::ui
