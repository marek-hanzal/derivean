#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

void computeColumnIsostasy(PlanetColumns& columns) noexcept {
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    columns.basaltThicknessMeters.resize(count, 0.0);
    columns.felsicThicknessMeters.resize(count, 0.0);
    columns.elevationMeters.resize(count, 0.0);
    if (count == 0U) {
        return;
    }

    const double basaltBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceBasaltDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceFelsicDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double keelBuoyancyFactor =
        cratonicKeelDensityDeficitKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;

    world::CompensatedSum weightedElevationSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
        const double basaltThickness = areaSquareMeters > 0.0
                                           ? columns.basaltMassKilograms[columnIndex] /
                                                 (referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters)
                                           : 0.0;
        const double felsicThickness = areaSquareMeters > 0.0
                                           ? columns.felsicMassKilograms[columnIndex] /
                                                 (referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters)
                                           : 0.0;
        columns.basaltThicknessMeters[columnIndex] = basaltThickness;
        columns.felsicThicknessMeters[columnIndex] = felsicThickness;

        const double temperatureContrastKelvin =
            std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
        const double thermalSubsidenceMeters = 0.5 * mantleThermalExpansionCoefficientPerKelvin *
                                               temperatureContrastKelvin *
                                               columns.lithosphereThicknessMeters[columnIndex];

        const double rawElevationMeters =
            basaltBuoyancyFactor * basaltThickness + felsicBuoyancyFactor * felsicThickness +
            keelBuoyancyFactor * columns.cratonicKeelThicknessMeters[columnIndex] - thermalSubsidenceMeters;
        columns.elevationMeters[columnIndex] = rawElevationMeters;

        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(weightedElevationSum, solidAngle * rawElevationMeters);
        world::accumulate(solidAngleSum, solidAngle);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanElevationMeters =
        totalSolidAngle > 0.0 ? (world::combined(weightedElevationSum) / totalSolidAngle) : 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        columns.elevationMeters[columnIndex] -= meanElevationMeters;
    }
}

} // namespace derivean::simulation::planetColumns
