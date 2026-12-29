#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers buildDerivedOutputBuffers(
    PlanetColumns& columns, std::size_t cellCount) noexcept {
    return columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers{
        .cellAreasSquareMeters = columns.grid->cellAreasSquareMeters.data(),
        .crustTemperaturesKelvin =
            columns.crustTemperatureKelvin.size() >= cellCount ? columns.crustTemperatureKelvin.data() : nullptr,
        .maficSilicateMassKilograms = columns.basaltMassKilograms.data(),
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
        .maficSilicateThicknessMeters = columns.basaltThicknessMeters.data(),
        .felsicThicknessMeters = columns.felsicThicknessMeters.data(),
        .crustalTotalThicknessMeters = columns.crustalTotalThicknessMeters.data(),
        .crustalTotalMassPerAreaKilogramsPerSquareMeter = columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.data(),
        .crustalAiryElevationMeters = columns.crustalAiryElevationMeters.data(),
        .crustalHydrostaticMomentKilogramsPerMeter = columns.crustalHydrostaticMomentKilogramsPerMeter.data(),
        .crustalThermalResistanceSquareMeterKelvinPerWatt =
            columns.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
        .crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt =
            columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.data(),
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

} // namespace derivean::simulation::planetColumns
