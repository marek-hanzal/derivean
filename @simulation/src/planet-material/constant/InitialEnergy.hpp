#pragma once

#include <array>

namespace derivean::simulation::planet {

// Scenario inputs relative to each solid at 0 K, in initial catalog order.
inline constexpr std::array initialSpecificEnergyJoulesPerKilogram{4'500'000, 4'000'000};
inline constexpr int maximumEnergyDeviationJoulesPerKilogram = 131'072;

} // namespace derivean::simulation::planet
