#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::planet {

// Integrate connected support from the displaced top of the selected column.
[[nodiscard]] std::optional<double> shellThicknessMeters(const world::MaterialInventory& inventory,
                                                         const HydrostaticProfile& profile, std::uint32_t cellIndex,
                                                         double durationSeconds = supportDurationSeconds);

[[nodiscard]] std::optional<std::vector<double>> shellThicknessesMeters(
    const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
    double durationSeconds = supportDurationSeconds);

} // namespace derivean::simulation::planet
