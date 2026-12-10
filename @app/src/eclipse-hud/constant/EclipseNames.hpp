#pragma once

#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "solar-eclipse/schema/SolarDiscOccultation.hpp"

#include <array>
#include <cstddef>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] constexpr std::string_view nameOfSolarEclipse(
    simulation::astronomy::SolarDiscOccultationKind kind) noexcept {
    constexpr std::array<std::string_view, 4> names{"None", "Partial", "Annular", "Total"};
    return names[static_cast<std::size_t>(kind)];
}

[[nodiscard]] constexpr std::string_view nameOfLunarEclipse(simulation::astronomy::LunarEclipseKind kind) noexcept {
    constexpr std::array<std::string_view, 4> names{"None", "Penumbral", "Partial", "Total"};
    return names[static_cast<std::size_t>(kind)];
}

} // namespace derivean::application::ui
