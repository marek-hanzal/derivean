#pragma once

#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-surface/schema/GranularSurfaceFace.hpp"
#include "granular-surface/schema/GranularSurfaceState.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {

struct AxialCell {
    int column;
    int row;
};

struct GranularSurfaceLab {
    std::vector<AxialCell> cells;
    std::vector<granularSurface::GranularSurfaceFace> faces;
    granularSurface::GranularSurfaceState initial;
};

inline constexpr int granularLabRadiusInCells = 2;
// Sauret et al. (2014): use the 138 mm drum bore as the span across five cell footprints.
inline constexpr double granularLabPitchMeters = 0.138 / (2 * granularLabRadiusInCells + 1);
inline constexpr double granularLabInventoryKilograms = 0.250;
inline constexpr granularSlope::GranularSlopeGeometry granularLabGeometry{
    (std::numbers::sqrt3 / 2.0) * granularLabPitchMeters * granularLabPitchMeters,
    granularLabPitchMeters,
    gravity::standardGravityMetersPerSecondSquared,
};
inline constexpr std::size_t granularLabStepBudget = 256;

[[nodiscard]] inline int axialCellDistance(AxialCell first, AxialCell second) noexcept {
    const int columnDifference = first.column - second.column;
    const int rowDifference = first.row - second.row;
    return std::max({std::abs(columnDifference), std::abs(rowDifference), std::abs(columnDifference + rowDifference)});
}

[[nodiscard]] inline GranularSurfaceLab makeGranularSurfaceLab() {
    GranularSurfaceLab lab;
    constexpr AxialCell origin{0, 0};
    constexpr auto& material = granularMaterial::referenceAquariumSand;
    // At a grade halfway between the two thresholds, the first ring is initially at rest.
    const double firstRingGrade = std::midpoint(std::tan(material.startAngleRadians), std::tan(material.stopAngleRadians));
    const double firstRingMass = firstRingGrade * granularLabPitchMeters * granularLabGeometry.cellAreaSquareMeters *
        material.bulkDensityKilogramsPerCubicMeter;
    const double centerMass = granularLabInventoryKilograms - 6.0 * firstRingMass;
    for (int row = -granularLabRadiusInCells; row <= granularLabRadiusInCells; ++row) {
        for (int column = -granularLabRadiusInCells; column <= granularLabRadiusInCells; ++column) {
            const AxialCell cell{column, row};
            const int distance = axialCellDistance(cell, origin);
            if (distance > granularLabRadiusInCells) {
                continue;
            }
            for (std::size_t other = 0; other < lab.cells.size(); ++other) {
                if (axialCellDistance(cell, lab.cells[other]) == 1) {
                    lab.faces.push_back({other, lab.cells.size()});
                }
            }
            lab.cells.push_back(cell);
            lab.initial.cellMassKilograms.push_back(distance == 0 ? centerMass : (distance == 1 ? firstRingMass : 0.0));
        }
    }
    lab.initial.faceTransferKilograms.resize(lab.faces.size());
    return lab;
}

} // namespace derivean::simulation::test
