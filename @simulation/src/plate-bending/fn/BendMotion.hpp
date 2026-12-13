#pragma once

#include "plate-bending/schema/BendLoading.hpp"
#include "plate-bending/schema/BendMotion.hpp"

#include <optional>

namespace derivean::simulation::planet {

// The maximum portion of accepted shortening that can follow the incoming plate.
// A valid zero leaves all transport in the ordinary shortening and sliding modes.
[[nodiscard]] std::optional<BendMotion> bendMotion(const BendLoading& loading) noexcept;

// Integrated pressure of the deflected strip. Use the actual occupied volume per unit area.
[[nodiscard]] std::optional<double> bendLoadNewtonsPerMeter(double reachMeters, double radiusMeters,
                                                            double equivalentThicknessMeters,
                                                            double pressureGradientPascalsPerMeter) noexcept;

} // namespace derivean::simulation::planet
