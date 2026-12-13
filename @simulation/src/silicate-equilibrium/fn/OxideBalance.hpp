#pragma once

#include "equilibrium/schema/Model.hpp"
#include "silicate-equilibrium/schema/OxideBalance.hpp"

#include <optional>
#include <string_view>

namespace derivean::simulation::silicate {

inline constexpr std::array<std::string_view, 5> phaseNames{"ferropericlase", "bridgmanite", "stishovite", "seifertite",
                                                            "liquid"};

[[nodiscard]] const equilibrium::Model& oxideModel();

// Comparison at the local dry-model pressure and temperature. Iron is ferrous
// within this subsystem. Do not assign residual oxygen or other elements to it.
[[nodiscard]] std::optional<OxideBalance> oxideBalance(const chemistry::ElementMasses& elementsKilograms,
                                                       double pressurePascals, double temperatureKelvin);

} // namespace derivean::simulation::silicate
