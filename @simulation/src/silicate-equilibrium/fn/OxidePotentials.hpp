#pragma once

#include "equilibrium/schema/MolarState.hpp"

#include <span>

namespace derivean::simulation::silicate {

inline constexpr std::size_t stishoviteMember = 4;
[[nodiscard]] double stishoviteTransitionKelvin(double pressurePascals);

[[nodiscard]] bool oxidePotentials(double pressurePascals, double temperatureKelvin,
                                   std::span<equilibrium::MolarState> states);

} // namespace derivean::simulation::silicate
