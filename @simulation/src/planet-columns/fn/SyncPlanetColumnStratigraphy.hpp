#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::simulation::planetColumns {

// Authoritative single refresh point synchronizing one column's hot derived 2D aggregate arrays, exposed-surface mask,
// Airy elevation, layered hydrostatic GPE moment, and serial thermal resistance directly from columns.stratigraphy.
void refreshColumnDerivedAggregatesFromStratigraphy(PlanetColumns& columns, std::size_t columnIndex) noexcept;

// Refreshes all columns' derived 2D arrays deterministically from columns.stratigraphy (1T == NT).
void refreshAllDerivedColumnAggregatesFromStratigraphy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Seeds one column's stratigraphic stack from legacy scalar bulk arrays (for initialization and synthetic test setup),
// then refreshes its derived 2D aggregate arrays.
void seedColumnStratigraphyFromBulkScalars(PlanetColumns& columns, std::size_t columnIndex);

// Seeds all columns' stratigraphic stacks from scalar bulk arrays and refreshes derived 2D aggregates.
void seedPlanetStratigraphyFromBulkScalars(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Returns pore fluid liberated from crustal horizons onto columnIndex without breaking the glaciated continental-ice
// invariant (waterMass == 0 && surfaceIceMass > 0) or altering frozen ice mass / fusion latent enthalpy.
inline void returnLiberatedPoreFluidToColumn(PlanetColumns& columns, std::size_t columnIndex,
                                             double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return;
    }
    const bool hasIce =
        columnIndex < columns.surfaceIceMassKilograms.size() && columns.surfaceIceMassKilograms[columnIndex] > 0.0;
    if (columns.waterMassKilograms[columnIndex] == 0.0 && hasIce) {
        const double existingIce = columns.surfaceIceMassKilograms[columnIndex];
        const double updatedWater = existingIce + fluidMassKilograms;
        columns.waterMassKilograms[columnIndex] = updatedWater;
        if (columnIndex < columns.surfaceIceFraction.size()) {
            columns.surfaceIceFraction[columnIndex] = std::clamp(existingIce / updatedWater, 0.0, 1.0);
        }
    } else {
        columns.waterMassKilograms[columnIndex] += fluidMassKilograms;
        if (hasIce && columnIndex < columns.surfaceIceFraction.size() &&
            columns.waterMassKilograms[columnIndex] > 0.0) {
            columns.surfaceIceFraction[columnIndex] = std::clamp(
                columns.surfaceIceMassKilograms[columnIndex] / columns.waterMassKilograms[columnIndex], 0.0, 1.0);
        }
    }
}

// Returns liberated pore fluid to columnIndex when submerged (waterMass > 0) or atmosphere is disabled; on dry or
// glaciated subaerial land with an active atmosphere, returns the runoff seepage mass to be accumulated
// deterministically into columns.atmosphere.condensedSurfaceWaterMassKilograms so dry continents never accumulate
// phantom puddles or break grounded continental ice (waterMass == 0 && surfaceIceMass > 0).
[[nodiscard]] inline double returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(PlanetColumns& columns,
                                                                               std::size_t columnIndex,
                                                                               double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return 0.0;
    }
    if (columns.parameters.enableAtmosphere && columns.waterMassKilograms[columnIndex] == 0.0) {
        return fluidMassKilograms;
    }
    returnLiberatedPoreFluidToColumn(columns, columnIndex, fluidMassKilograms);
    return 0.0;
}

// Withdraws unfrozen surface water into newly deposited subaqueous pore space while preserving surfaceIceMass <=
// waterMass and keeping surfaceIceFraction synchronized.
inline void withdrawUnfrozenSurfaceWaterForPoreSaturation(PlanetColumns& columns, std::size_t columnIndex,
                                                          double requestedWaterMassKilograms) noexcept {
    if (!(requestedWaterMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return;
    }
    const double currentIce =
        columnIndex < columns.surfaceIceMassKilograms.size() ? columns.surfaceIceMassKilograms[columnIndex] : 0.0;
    const double currentWater = columns.waterMassKilograms[columnIndex];
    const double unfrozenWater = std::max(0.0, currentWater - currentIce);
    const double withdrawnWater = std::min(unfrozenWater, requestedWaterMassKilograms);
    const double updatedWater = std::max(currentIce, currentWater - withdrawnWater);
    columns.waterMassKilograms[columnIndex] = updatedWater;
    if (currentIce > 0.0 && updatedWater > 0.0 && columnIndex < columns.surfaceIceFraction.size()) {
        columns.surfaceIceFraction[columnIndex] = std::clamp(currentIce / updatedWater, 0.0, 1.0);
    }
}

} // namespace derivean::simulation::planetColumns
