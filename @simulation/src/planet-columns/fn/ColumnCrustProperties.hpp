#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/ColumnCrustBulkProperties.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Computes exact constituent-volume crust thickness, bulk density, and constituent mass fractions across basalt,
// felsic, and surface metallic iron so planetary simulation, impact targeting, relief, and inspection share one rule.
[[nodiscard]] inline ColumnCrustBulkProperties computeColumnCrustBulkProperties(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    ColumnCrustBulkProperties properties{};
    if (!columns.grid || columnIndex >= columns.columnCount()) {
        return properties;
    }
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
    const double silicateMass = basaltMass + felsicMass;
    const double totalMass = silicateMass + surfaceIronMass;
    const double areaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);

    properties.totalMassKilograms = totalMass;
    properties.silicateMassKilograms = silicateMass;
    if (!(totalMass > 0.0)) {
        properties.bulkDensityKilogramsPerCubicMeter = referenceMantleDensityKilogramsPerCubicMeter;
        return properties;
    }

    const double totalVolume = (basaltMass / referenceBasaltDensityKilogramsPerCubicMeter) +
                               (felsicMass / referenceFelsicDensityKilogramsPerCubicMeter) +
                               (surfaceIronMass / referenceIronDensityKilogramsPerCubicMeter);
    properties.totalVolumeCubicMeters = totalVolume;
    properties.totalThicknessMeters = totalVolume / areaSquareMeters;
    properties.bulkDensityKilogramsPerCubicMeter =
        totalVolume > 0.0 ? (totalMass / totalVolume) : referenceBasaltDensityKilogramsPerCubicMeter;
    properties.felsicMassFraction = std::clamp(felsicMass / totalMass, 0.0, 1.0);
    properties.ironMassFraction = std::clamp(surfaceIronMass / totalMass, 0.0, 1.0);
    properties.felsicSilicateFraction = silicateMass > 0.0 ? std::clamp(felsicMass / silicateMass, 0.0, 1.0) : 0.0;
    return properties;
}

} // namespace derivean::simulation::planetColumns
