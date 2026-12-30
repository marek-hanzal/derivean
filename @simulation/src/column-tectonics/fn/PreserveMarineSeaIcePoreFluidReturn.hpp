#pragma once

#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::columnTectonics::detail {

// Releases crustal pore fluid into a column while preserving Hibler (1979) floating marine sea-ice area cover when the
// receiving column is already submerged beneath floating sea ice (preventing deep-ocean waterMass from overwriting
// fractional sea-ice area cover with iceMass / totalOceanColumnMass).
inline void returnLiberatedPoreFluidPreservingMarineSeaIce(planetColumns::PlanetColumns& columns,
                                                           std::size_t columnIndex,
                                                           double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return;
    }
    const bool hadFloatingMarineSeaIce =
        columns.waterMassKilograms[columnIndex] > 0.0 && columnIndex < columns.surfaceIceMassKilograms.size() &&
        columns.surfaceIceMassKilograms[columnIndex] > 0.0 && columnIndex < columns.surfaceIceFraction.size() &&
        columns.surfaceIceFraction[columnIndex] > 0.0;
    const double priorMarineAreaCover = hadFloatingMarineSeaIce ? columns.surfaceIceFraction[columnIndex] : 0.0;
    planetColumns::returnLiberatedPoreFluidToColumn(columns, columnIndex, fluidMassKilograms);
    if (hadFloatingMarineSeaIce && columns.waterMassKilograms[columnIndex] > 0.0 &&
        columns.surfaceIceMassKilograms[columnIndex] > 0.0) {
        columns.surfaceIceFraction[columnIndex] = std::clamp(priorMarineAreaCover, 1.0e-12, 1.0);
    }
}

[[nodiscard]] inline double returnLiberatedPoreFluidOrAtmosphereRunoffPreservingMarineSeaIce(
    planetColumns::PlanetColumns& columns, std::size_t columnIndex, double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return 0.0;
    }
    if (columns.parameters.enableAtmosphere && columns.waterMassKilograms[columnIndex] == 0.0) {
        return fluidMassKilograms;
    }
    returnLiberatedPoreFluidPreservingMarineSeaIce(columns, columnIndex, fluidMassKilograms);
    return 0.0;
}

} // namespace derivean::simulation::columnTectonics::detail
