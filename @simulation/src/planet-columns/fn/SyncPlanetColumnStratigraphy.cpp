#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers buildDerivedOutputBuffers(
    PlanetColumns& columns, std::size_t cellCount) noexcept {
    return columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers{
        .cellAreasSquareMeters = columns.grid->cellAreasSquareMeters.data(),
        .crustTemperaturesKelvin =
            columns.crustTemperatureKelvin.size() >= cellCount ? columns.crustTemperatureKelvin.data() : nullptr,
        .basaltMassKilograms = columns.basaltMassKilograms.data(),
        .felsicMassKilograms = columns.felsicMassKilograms.data(),
        .coarseSiliciclasticMassKilograms = columns.coarseSiliciclasticMassKilograms.data(),
        .fineSiliciclasticMassKilograms = columns.fineSiliciclasticMassKilograms.data(),
        .crustCarbonateCarbonDioxideMassKilograms = columns.crustCarbonateCarbonDioxideMassKilograms.data(),
        .evaporiteThicknessMeters = columns.evaporiteThicknessMeters.data(),
        .surfaceIronMassKilograms = columns.surfaceIronMassKilograms.data(),
        .crustalPoreFluidMassKilograms = columns.crustalPoreFluidMassKilograms.data(),
        .sedimentLithificationFraction = columns.sedimentLithificationFraction.data(),
        .soilRegolithMassKilograms =
            columns.soilRegolithMassKilograms.size() >= cellCount ? columns.soilRegolithMassKilograms.data() : nullptr,
        .biogenicCarbonateCarbonDioxideMassKilograms =
            columns.biogenicCarbonateCarbonDioxideMassKilograms.size() >= cellCount
                ? columns.biogenicCarbonateCarbonDioxideMassKilograms.data()
                : nullptr,
        .basaltThicknessMeters = columns.basaltThicknessMeters.data(),
        .felsicThicknessMeters = columns.felsicThicknessMeters.data(),
        .crustalTotalThicknessMeters = columns.crustalTotalThicknessMeters.data(),
        .crustalTotalMassPerAreaKilogramsPerSquareMeter = columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.data(),
        .crustalAiryElevationMeters = columns.crustalAiryElevationMeters.data(),
        .crustalHydrostaticMomentKilogramsPerMeter = columns.crustalHydrostaticMomentKilogramsPerMeter.data(),
        .crustalThermalResistanceSquareMeterKelvinPerWatt =
            columns.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
        .crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt =
            columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.data(),
        .maximumEvaporiteThicknessMeters = maximumEvaporiteThicknessMeters,
        .referenceMantleDensityKilogramsPerCubicMeter = referenceMantleDensityKilogramsPerCubicMeter,
    };
}

} // namespace

columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers buildStratigraphyDerivedOutputBuffers(
    PlanetColumns& columns) noexcept {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return {};
    }
    return buildDerivedOutputBuffers(columns, columns.grid->totalCellCount);
}

void refreshColumnDerivedAggregatesFromStratigraphy(PlanetColumns& columns, std::size_t columnIndex) noexcept {
    if (!columns.grid || columnIndex >= columns.grid->totalCellCount) {
        return;
    }
    const auto outputs = buildDerivedOutputBuffers(columns, columns.grid->totalCellCount);
    columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedForColumn(columns.stratigraphy, columnIndex, outputs);
}

void refreshAllDerivedColumnAggregatesFromStratigraphy(PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return;
    }
    const std::uint32_t cellCount = columns.grid->totalCellCount;
    const auto outputs = buildDerivedOutputBuffers(columns, cellCount);
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRange(
                                        columns.stratigraphy, beginIndex, endIndex, outputs);
                                });
}

namespace {

void seedPreallocatedColumnStratigraphyFromBulkScalars(PlanetColumns& columns, std::size_t columnIndex) noexcept {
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
    seedPreallocatedColumnStratigraphyFromBulkScalars(columns, columnIndex);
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
                                        seedPreallocatedColumnStratigraphyFromBulkScalars(columns, columnIndex);
                                    }
                                });
}

} // namespace derivean::simulation::planetColumns
