#include "granular-surface-fixture/fn/MakeGranularSurfaceLab.hpp"

#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-surface-fixture/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-fixture/fn/MeasureAxialCellDistance.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::granularSurfaceLab {

GranularSurfaceLab makeGranularSurfaceLab() {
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

} // namespace derivean::simulation::granularSurfaceLab
