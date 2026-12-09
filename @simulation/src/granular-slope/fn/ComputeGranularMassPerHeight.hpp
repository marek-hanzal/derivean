#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"

#include <cmath>
#include <numbers>
#include <optional>

namespace derivean::simulation::granularSlope {

[[nodiscard]] inline std::optional<double> computeGranularMassPerHeight(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material) noexcept {
    if (!std::isfinite(geometry.cellAreaSquareMeters) || geometry.cellAreaSquareMeters <= 0.0 ||
        !std::isfinite(geometry.centerSpacingMeters) || geometry.centerSpacingMeters <= 0.0 ||
        !std::isfinite(geometry.gravityMetersPerSecondSquared) || geometry.gravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(material.bulkDensityKilogramsPerCubicMeter) || material.bulkDensityKilogramsPerCubicMeter <= 0.0 ||
        !(0.0 <= material.stopAngleRadians && material.stopAngleRadians < material.startAngleRadians &&
            material.startAngleRadians < std::numbers::pi / 2.0)) {
        return std::nullopt;
    }
    const double massPerHeight = geometry.cellAreaSquareMeters * material.bulkDensityKilogramsPerCubicMeter;
    if (!std::isfinite(massPerHeight) || massPerHeight <= 0.0) {
        return std::nullopt;
    }
    return massPerHeight;
}

} // namespace derivean::simulation::granularSlope
