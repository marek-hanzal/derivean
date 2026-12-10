#include "granular-surface-fixture/fn/MakeGranularLabBed.hpp"

#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-surface-fixture/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-fixture/fn/MeasureAxialCellEast.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::granularSurfaceLab {

double granularLabInclineGrade() noexcept {
    // Reuse the mild-slope fixture's half-start grade for the bed.
    return 0.5 * std::tan(granularMaterial::referenceAquariumSand.startAngleRadians);
}

std::vector<double> makeGranularLabBed(std::span<const AxialCell> cells, double downhillEastGrade) {
    std::vector<double> elevations;
    elevations.reserve(cells.size());
    double lowest = 0.0;
    for (const AxialCell cell : cells) {
        const double elevation = -axialCellEastMeters(cell, granularLabPitchMeters) * downhillEastGrade;
        lowest = std::min(lowest, elevation);
        elevations.push_back(elevation);
    }
    for (double& elevation : elevations) {
        elevation -= lowest;
    }
    return elevations;
}

} // namespace derivean::simulation::granularSurfaceLab
