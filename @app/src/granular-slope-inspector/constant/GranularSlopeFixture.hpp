#pragma once

#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-slope/schema/GranularSlopeState.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include <cmath>

namespace derivean::application::ui {

// Two square cells span the 138 mm drum bore in Sauret et al. (2014).
inline constexpr double granularSlopeFixtureWidthMeters = 0.138;
inline constexpr double granularSlopeCellSideMeters = granularSlopeFixtureWidthMeters / 2.0;
inline constexpr double granularSlopeFixtureMassKilograms = 1.0;
inline constexpr simulation::granularSlope::GranularSlopeGeometry granularSlopeFixtureGeometry{
    granularSlopeCellSideMeters * granularSlopeCellSideMeters,
    granularSlopeCellSideMeters,
    simulation::gravity::standardGravityMetersPerSecondSquared,
};

[[nodiscard]] inline simulation::granularSlope::GranularSlopeState initialGranularSlope(bool steep) noexcept {
    const auto& material = simulation::granularMaterial::referenceAquariumSand;
    // Keep the inventory fixed and choose grades on either side of the measured start angle.
    const double slopeRelativeToStart = steep ? 1.5 : 0.5;
    const double riseMeters =
        granularSlopeFixtureGeometry.centerSpacingMeters * std::tan(material.startAngleRadians) * slopeRelativeToStart;
    const double massOffset = 0.5 * riseMeters * granularSlopeFixtureGeometry.cellAreaSquareMeters *
        material.bulkDensityKilogramsPerCubicMeter;
    return {0.5 * granularSlopeFixtureMassKilograms + massOffset, 0.5 * granularSlopeFixtureMassKilograms - massOffset};
}

} // namespace derivean::application::ui
