#pragma once

#include "granular-pile/schema/GranularPileState.hpp"
#include "granular-slope-inspector/constant/GranularSlopeFixture.hpp"

#include <cmath>

namespace derivean::application::ui {

// Extend the two-cell reference by one cell at the same spacing and mass per cell.
inline constexpr double granularPileWidthMeters = 3.0 * granularSlopeCellSideMeters;
inline constexpr double granularPileMeanCellMassKilograms = granularSlopeFixtureMassKilograms / 2.0;

[[nodiscard]] inline simulation::granularPile::GranularPileState initialGranularPile(bool steep) noexcept {
    const auto& material = simulation::granularMaterial::referenceAquariumSand;
    const double gradeRelativeToStart = steep ? 1.5 : 0.5;
    const double heightDifference =
        granularSlopeFixtureGeometry.centerSpacingMeters * std::tan(material.startAngleRadians) * gradeRelativeToStart;
    const double massDifference = heightDifference * granularSlopeFixtureGeometry.cellAreaSquareMeters *
        material.bulkDensityKilogramsPerCubicMeter;
    const double shoulderMass = granularPileMeanCellMassKilograms - massDifference / 3.0;
    return {shoulderMass, shoulderMass + massDifference, shoulderMass};
}

} // namespace derivean::application::ui
