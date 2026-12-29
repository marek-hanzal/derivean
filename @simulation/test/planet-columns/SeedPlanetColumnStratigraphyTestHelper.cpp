#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns {
namespace {

void seedPreallocatedColumnStratigraphyFromBulkScalarsForTest(PlanetColumns& columns,
                                                              std::size_t columnIndex) noexcept {
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    const double inverseArea = 1.0 / cellArea;
    const double evaporitePerArea = std::max(0.0, columns.evaporiteThicknessMeters[columnIndex]) *
                                    columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    const double poreFluidPerArea =
        columnIndex < columns.crustalPoreFluidMassKilograms.size()
            ? (std::max(0.0, columns.crustalPoreFluidMassKilograms[columnIndex]) * inverseArea)
            : 0.0;
    const float damage = columnIndex < columns.brittleDamage.size()
                             ? static_cast<float>(std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0))
                             : 0.0F;
    columnStratigraphy::populatePreallocatedColumnStratigraphyFromBulkArealDensities(
        columns.stratigraphy, columnIndex, std::max(0.0, columns.basaltMassKilograms[columnIndex]) * inverseArea,
        std::max(0.0, columns.felsicMassKilograms[columnIndex]) * inverseArea,
        std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]) * inverseArea,
        std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]) * inverseArea,
        std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) * inverseArea, evaporitePerArea,
        std::max(0.0, columns.surfaceIronMassKilograms[columnIndex]) * inverseArea, poreFluidPerArea,
        columnIndex < columns.sedimentLithificationFraction.size() ? columns.sedimentLithificationFraction[columnIndex]
                                                                   : 0.0,
        damage, 0.0F);
    refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
}

} // namespace

void seedColumnStratigraphyFromBulkScalars(PlanetColumns& columns, std::size_t columnIndex) {
    if (!columns.grid || columnIndex >= columns.grid->totalCellCount) {
        return;
    }
    const std::uint32_t cellCount = columns.grid->totalCellCount;
    if (columns.stratigraphy.columnCount != cellCount || columns.stratigraphy.activeUnitCount.size() != cellCount) {
        columnStratigraphy::initializeColumnStratigraphyState(columns.stratigraphy, cellCount, 3U);
    } else {
        columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 3U);
    }
    seedPreallocatedColumnStratigraphyFromBulkScalarsForTest(columns, columnIndex);
}

void seedPlanetStratigraphyFromBulkScalars(PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return;
    }
    const std::uint32_t cellCount = columns.grid->totalCellCount;
    if (columns.stratigraphy.columnCount != cellCount || columns.stratigraphy.activeUnitCount.size() != cellCount) {
        columnStratigraphy::initializeColumnStratigraphyState(columns.stratigraphy, cellCount, 3U);
    } else {
        columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 3U);
    }
    columns.crustalPoreFluidMassKilograms.resize(cellCount, 0.0);
    columns.crustalTotalThicknessMeters.resize(cellCount, 0.0);
    columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.resize(cellCount, 0.0);
    columns.crustalAiryElevationMeters.resize(cellCount, 0.0);
    columns.crustalHydrostaticMomentKilogramsPerMeter.resize(cellCount, 0.0);
    columns.crustalThermalResistanceSquareMeterKelvinPerWatt.resize(cellCount, 0.0);
    columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.resize(cellCount, 0.0);

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        seedPreallocatedColumnStratigraphyFromBulkScalarsForTest(columns, columnIndex);
                                    }
                                });
}

} // namespace derivean::simulation::planetColumns
