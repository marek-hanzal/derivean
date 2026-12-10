#pragma once

#include "lunar-observation/schema/LunarPhase.hpp"

#include <array>
#include <cstddef>
#include <string_view>

namespace derivean::application::ui {

inline constexpr std::array<std::string_view, 8> lunarPhaseNames{
    "New Moon",  "Waxing crescent", "First quarter", "Waxing gibbous",
    "Full Moon", "Waning gibbous",  "Last quarter",  "Waning crescent",
};

[[nodiscard]] constexpr std::string_view nameOfLunarPhase(simulation::astronomy::LunarPhase phase) noexcept {
    return lunarPhaseNames[static_cast<std::size_t>(phase)];
}

} // namespace derivean::application::ui
