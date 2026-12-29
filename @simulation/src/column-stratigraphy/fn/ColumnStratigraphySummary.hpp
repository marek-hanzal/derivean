#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyDerivedSummary.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

namespace detail {
struct StratigraphicLayerReadPointers;
} // namespace detail

// Non-owning raw SoA output buffer spans for chunk-hoisted synchronization of derived 2D column aggregates directly
// from authoritative ColumnStratigraphyState without cross-module coupling or per-column indirection overhead.
struct ColumnStratigraphyDerivedOutputBuffers {
    const double* cellAreasSquareMeters = nullptr;
    const double* crustTemperaturesKelvin = nullptr;
    double* maficSilicateMassKilograms = nullptr;
    double* felsicMassKilograms = nullptr;
    double* coarseSiliciclasticMassKilograms = nullptr;
    double* fineSiliciclasticMassKilograms = nullptr;
    double* crustCarbonateCarbonDioxideMassKilograms = nullptr;
    double* evaporiteThicknessMeters = nullptr;
    double* surfaceIronMassKilograms = nullptr;
    double* crustalPoreFluidMassKilograms = nullptr;
    double* sedimentLithificationFraction = nullptr;
    double* soilRegolithMassKilograms = nullptr;
    double* biogenicCarbonateCarbonDioxideMassKilograms = nullptr;
    double* maficSilicateThicknessMeters = nullptr;
    double* felsicThicknessMeters = nullptr;
    double* crustalTotalThicknessMeters = nullptr;
    double* crustalTotalMassPerAreaKilogramsPerSquareMeter = nullptr;
    double* crustalAiryElevationMeters = nullptr;
    double* crustalHydrostaticMomentKilogramsPerMeter = nullptr;
    double* crustalThermalResistanceSquareMeterKelvinPerWatt = nullptr;
    double* crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt = nullptr;
    double referenceMantleDensityKilogramsPerCubicMeter = 3'300.0;
};

// Evaluates exact column-integrated solid/fluid areal mass densities, bulk thickness, layered hydrostatic GPE moment,
// full/upper-half serial thermal resistance, sediment cementation average, and exposed surface mask properties in one
// deterministic pass from Moho (0) to exposed surface (activeUnitCount - 1).
[[nodiscard]] ColumnStratigraphyDerivedSummary evaluateColumnStratigraphyDerivedSummary(
    const ColumnStratigraphyState& state, std::size_t columnIndex, double referenceTemperatureKelvin = 300.0) noexcept;

// Writes the exposed-surface mask fields of summary into state.exposedSurface[columnIndex].
void writeExposedSurfaceSummaryForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                         const ColumnStratigraphyDerivedSummary& summary) noexcept;

// Writes the cached per-column evaporite and dissolved pore solute areal totals into state.evaporiteAndSoluteTotals.
void writeEvaporiteAndSoluteTotalsForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                            const ColumnStratigraphyDerivedSummary& summary) noexcept;

// Evaluates and writes derived 2D column aggregates, cached solute/evaporite totals, and exposed-surface masks for a
// single column directly without staging a multi-column cache tile (bitwise identical to the chunk-hoisted batch pass).
void evaluateAndWriteColumnStratigraphyDerivedForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                        const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept;

// Chunk-hoisted batch pass evaluating and writing derived 2D column aggregates, cached solute/evaporite totals, and
// exposed-surface masks for columnIndex in [beginIndex, endIndex) with identical floating-point results to per-column
// evaluation (1T == NT).
void evaluateAndWriteColumnStratigraphyDerivedRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                    std::size_t endIndex,
                                                    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept;

// Chunk-hoisted batch pass using caller-supplied layer read pointers for columnIndex in [beginIndex, endIndex).
void evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(
    ColumnStratigraphyState& state, const detail::StratigraphicLayerReadPointers* layerPointers,
    std::uint32_t allocatedLayerCount, std::size_t beginIndex, std::size_t endIndex,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept;

// Refreshes every column with a set bit in mutatedMask over [blockBegin, blockBegin + 64) using chunk-hoisted layer
// read pointers, avoiding redundant per-run pointer-table builds during sparse block updates.
inline void evaluateAndWriteColumnStratigraphyDerivedMaskWithPointers(
    ColumnStratigraphyState& state, const detail::StratigraphicLayerReadPointers* layerPointers,
    std::uint32_t allocatedLayerCount, std::size_t blockBegin, std::uint64_t mutatedMask,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    while (mutatedMask != 0ULL) {
        const unsigned int runBeginOffset = static_cast<unsigned int>(std::countr_zero(mutatedMask));
        const unsigned int runLength = static_cast<unsigned int>(std::countr_one(mutatedMask >> runBeginOffset));
        evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(state, layerPointers, allocatedLayerCount,
                                                                   blockBegin + runBeginOffset,
                                                                   blockBegin + runBeginOffset + runLength, outputs);
        const unsigned int runEndOffset = runBeginOffset + runLength;
        if (runEndOffset >= 64U) {
            break;
        }
        mutatedMask &= (~0ULL) << runEndOffset;
    }
}

// Fast top-down refresh of state.exposedSurface for columns in [beginIndex, endIndex), stopping each column once
// surfaceExposureMaskThicknessMeters (200 m) is covered without evaluating deep thermal conductivities.
void refreshColumnStratigraphyExposedSurfaceRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                  std::size_t endIndex) noexcept;

// Allocation-free variant for preallocated stratigraphy states (state.layers.size() >= 3) safe inside parallel chunks.
void populatePreallocatedColumnStratigraphyFromBulkArealDensities(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficMassPerAreaKilogramsPerSquareMeter,
    double felsicMassPerAreaKilogramsPerSquareMeter, double coarseClasticMassPerAreaKilogramsPerSquareMeter,
    double fineClasticMassPerAreaKilogramsPerSquareMeter,
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, double evaporiteMassPerAreaKilogramsPerSquareMeter,
    double surfaceIronMassPerAreaKilogramsPerSquareMeter, double poreFluidMassPerAreaKilogramsPerSquareMeter,
    double sedimentLithificationFraction = 0.0, float brittleDamageFraction = 0.0F,
    float depositionTimeGigayears = 0.0F) noexcept;

// Populates a column's stratigraphic stack cleanly from bulk areal mass densities [kg/m^2] into ordered horizons:
//   unit 0: basal crystalline mafic silicate + surface iron
//   unit 1: crystalline felsic crust (when present)
//   unit 2: surficial sediments / carbonate / evaporite / pore fluid (when present)
// Ensures deterministic synthetic test fixtures and planetary initialization share one canonical horizon layout.
void populateColumnStratigraphyFromBulkArealDensities(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficMassPerAreaKilogramsPerSquareMeter,
    double felsicMassPerAreaKilogramsPerSquareMeter, double coarseClasticMassPerAreaKilogramsPerSquareMeter,
    double fineClasticMassPerAreaKilogramsPerSquareMeter,
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, double evaporiteMassPerAreaKilogramsPerSquareMeter,
    double surfaceIronMassPerAreaKilogramsPerSquareMeter, double poreFluidMassPerAreaKilogramsPerSquareMeter,
    double sedimentLithificationFraction = 0.0, float brittleDamageFraction = 0.0F,
    float depositionTimeGigayears = 0.0F);

} // namespace derivean::simulation::columnStratigraphy
