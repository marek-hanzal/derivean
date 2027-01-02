#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

struct DerivedOutputFixture {
    std::vector<double> cellAreasSquareMeters;
    std::vector<double> crustTemperaturesKelvin;
    std::vector<double> maficSilicateMassKilograms;
    std::vector<double> felsicMassKilograms;
    std::vector<double> coarseSiliciclasticMassKilograms;
    std::vector<double> fineSiliciclasticMassKilograms;
    std::vector<double> crustCarbonateCarbonDioxideMassKilograms;
    std::vector<double> evaporiteThicknessMeters;
    std::vector<double> surfaceIronMassKilograms;
    std::vector<double> crustalPoreFluidMassKilograms;
    std::vector<double> sedimentLithificationFraction;
    std::vector<double> maficSilicateThicknessMeters;
    std::vector<double> felsicThicknessMeters;
    std::vector<double> crustalTotalThicknessMeters;
    std::vector<double> crustalTotalMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> crustalAiryElevationMeters;
    std::vector<double> crustalHydrostaticMomentKilogramsPerMeter;
    std::vector<double> crustalThermalResistanceSquareMeterKelvinPerWatt;
    std::vector<double> crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt;

    explicit DerivedOutputFixture(std::size_t columnCount)
        : cellAreasSquareMeters(columnCount, 1.0e8), crustTemperaturesKelvin(columnCount, 360.0),
          maficSilicateMassKilograms(columnCount, -1.0), felsicMassKilograms(columnCount, -1.0),
          coarseSiliciclasticMassKilograms(columnCount, -1.0), fineSiliciclasticMassKilograms(columnCount, -1.0),
          crustCarbonateCarbonDioxideMassKilograms(columnCount, -1.0), evaporiteThicknessMeters(columnCount, -1.0),
          surfaceIronMassKilograms(columnCount, -1.0), crustalPoreFluidMassKilograms(columnCount, -1.0),
          sedimentLithificationFraction(columnCount, -1.0), maficSilicateThicknessMeters(columnCount, -1.0),
          felsicThicknessMeters(columnCount, -1.0), crustalTotalThicknessMeters(columnCount, -1.0),
          crustalTotalMassPerAreaKilogramsPerSquareMeter(columnCount, -1.0),
          crustalAiryElevationMeters(columnCount, -1.0), crustalHydrostaticMomentKilogramsPerMeter(columnCount, -1.0),
          crustalThermalResistanceSquareMeterKelvinPerWatt(columnCount, -1.0),
          crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt(columnCount, -1.0) {
    }

    [[nodiscard]] columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers buffers() noexcept {
        return columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers{
            .cellAreasSquareMeters = cellAreasSquareMeters.data(),
            .crustTemperaturesKelvin = crustTemperaturesKelvin.data(),
            .maficSilicateMassKilograms = maficSilicateMassKilograms.data(),
            .felsicMassKilograms = felsicMassKilograms.data(),
            .coarseSiliciclasticMassKilograms = coarseSiliciclasticMassKilograms.data(),
            .fineSiliciclasticMassKilograms = fineSiliciclasticMassKilograms.data(),
            .crustCarbonateCarbonDioxideMassKilograms = crustCarbonateCarbonDioxideMassKilograms.data(),
            .evaporiteThicknessMeters = evaporiteThicknessMeters.data(),
            .surfaceIronMassKilograms = surfaceIronMassKilograms.data(),
            .crustalPoreFluidMassKilograms = crustalPoreFluidMassKilograms.data(),
            .sedimentLithificationFraction = sedimentLithificationFraction.data(),
            .maficSilicateThicknessMeters = maficSilicateThicknessMeters.data(),
            .felsicThicknessMeters = felsicThicknessMeters.data(),
            .crustalTotalThicknessMeters = crustalTotalThicknessMeters.data(),
            .crustalTotalMassPerAreaKilogramsPerSquareMeter = crustalTotalMassPerAreaKilogramsPerSquareMeter.data(),
            .crustalAiryElevationMeters = crustalAiryElevationMeters.data(),
            .crustalHydrostaticMomentKilogramsPerMeter = crustalHydrostaticMomentKilogramsPerMeter.data(),
            .crustalThermalResistanceSquareMeterKelvinPerWatt = crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
            .crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt =
                crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.data(),
        };
    }
};

[[nodiscard]] bool exposedSurfaceBitwiseEqual(const columnStratigraphy::ExposedSurfaceHorizonSummary& left,
                                              const columnStratigraphy::ExposedSurfaceHorizonSummary& right) noexcept {
    return vectorsBitwiseEqual(left.exposedThicknessMeters, right.exposedThicknessMeters) &&
           vectorsBitwiseEqual(left.exposedCrystallineMaficFraction, right.exposedCrystallineMaficFraction) &&
           vectorsBitwiseEqual(left.exposedCrystallineFelsicFraction, right.exposedCrystallineFelsicFraction) &&
           vectorsBitwiseEqual(left.exposedCoarseClasticFraction, right.exposedCoarseClasticFraction) &&
           vectorsBitwiseEqual(left.exposedFineClasticFraction, right.exposedFineClasticFraction) &&
           vectorsBitwiseEqual(left.exposedCarbonateFraction, right.exposedCarbonateFraction) &&
           vectorsBitwiseEqual(left.exposedEvaporiteFraction, right.exposedEvaporiteFraction) &&
           vectorsBitwiseEqual(left.exposedCementationFraction, right.exposedCementationFraction);
}

void checkZeroSolidPositiveSoluteVectorizedAndScalarParity(int& failures) {
    // 19 columns ensures full Highway SIMD vectors plus a non-aligned scalar tail.
    constexpr std::uint32_t columnCount = 19U;
    columnStratigraphy::ColumnStratigraphyState baseState{};
    columnStratigraphy::initializeColumnStratigraphyState(baseState, columnCount, 2U);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        baseState.activeUnitCount[columnIndex] = 1U;
        auto& layerZero = baseState.layers[0U];
        layerZero.cementationFraction[columnIndex] = 0.65F;
        layerZero.brittleDamageFraction[columnIndex] = 0.25F;
        if (columnIndex % 3U == 0U) {
            // Pure dissolved solute with zero solid mass and zero pore fluid: must never evaluate 0.0 / 0.0.
            layerZero.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = 42.0;
            layerZero.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = 18.5;
            layerZero.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = 115.0;
        } else if (columnIndex % 3U == 1U) {
            layerZero.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = 2.0e6;
            layerZero.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = 1.5e6;
            layerZero.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex] = 1.0e5;
            layerZero.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = 25.0;
        } else {
            // Zero-solid and zero-solute pure-crystalline active horizon.
            layerZero.cementationFraction[columnIndex] = 0.80F;
        }
    }

    auto singleState = baseState;
    auto rangeState = baseState;
    DerivedOutputFixture singleOutputs(columnCount);
    DerivedOutputFixture rangeOutputs(columnCount);
    const auto singleBuffers = singleOutputs.buffers();
    const auto rangeBuffers = rangeOutputs.buffers();
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedForColumn(singleState, columnIndex, singleBuffers);
    }
    columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRange(rangeState, 0U, columnCount, rangeBuffers);

    bool allFiniteAndZeroSolidClean = true;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double singleThickness = singleOutputs.crustalTotalThicknessMeters[columnIndex];
        const double rangeThickness = rangeOutputs.crustalTotalThicknessMeters[columnIndex];
        const double singleResistance = singleOutputs.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex];
        const double rangeResistance = rangeOutputs.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex];
        const double singleUpperHalf =
            singleOutputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex];
        const double rangeUpperHalf =
            rangeOutputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex];
        const bool finite = std::isfinite(singleThickness) && std::isfinite(rangeThickness) &&
                            std::isfinite(singleResistance) && std::isfinite(rangeResistance) &&
                            std::isfinite(singleUpperHalf) && std::isfinite(rangeUpperHalf);
        if (!finite) {
            allFiniteAndZeroSolidClean = false;
        }
        if (columnIndex % 3U != 1U) {
            if (singleThickness != 0.0 || rangeThickness != 0.0 || singleResistance != 0.0 || rangeResistance != 0.0 ||
                singleUpperHalf != 0.0 || rangeUpperHalf != 0.0) {
                allFiniteAndZeroSolidClean = false;
            }
        }
    }

    const bool exactParity =
        vectorsBitwiseEqual(singleOutputs.crustalTotalThicknessMeters, rangeOutputs.crustalTotalThicknessMeters) &&
        vectorsBitwiseEqual(singleOutputs.crustalTotalMassPerAreaKilogramsPerSquareMeter,
                            rangeOutputs.crustalTotalMassPerAreaKilogramsPerSquareMeter) &&
        vectorsBitwiseEqual(singleOutputs.crustalThermalResistanceSquareMeterKelvinPerWatt,
                            rangeOutputs.crustalThermalResistanceSquareMeterKelvinPerWatt) &&
        vectorsBitwiseEqual(singleOutputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt,
                            rangeOutputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt) &&
        vectorsBitwiseEqual(singleOutputs.crustalHydrostaticMomentKilogramsPerMeter,
                            rangeOutputs.crustalHydrostaticMomentKilogramsPerMeter) &&
        vectorsBitwiseEqual(singleOutputs.crustalAiryElevationMeters, rangeOutputs.crustalAiryElevationMeters) &&
        exposedSurfaceBitwiseEqual(singleState.exposedSurface, rangeState.exposedSurface);

    requireSimulationCondition(
        failures, allFiniteAndZeroSolidClean && exactParity,
        "Zero-solid positive-solute horizons produce finite 0.0 resistance with exact scalar == Highway SIMD parity");
}

void checkExposedCementationSingleVersusRangeAndRefreshParity(int& failures) {
    constexpr std::uint32_t columnCount = 12U;
    columnStratigraphy::ColumnStratigraphyState baseState{};
    columnStratigraphy::initializeColumnStratigraphyState(baseState, columnCount, 2U);
    // Column 0: activeCount == 0 (empty column).
    baseState.activeUnitCount[0U] = 0U;
    // Column 1: activeCount == 1, pure-crystalline zero-thickness horizon with non-zero stored cementation/damage.
    baseState.activeUnitCount[1U] = 1U;
    baseState.layers[0U].cementationFraction[1U] = 0.75F;
    baseState.layers[0U].brittleDamageFraction[1U] = 0.45F;
    // Column 2: activeCount == 1, zero-solid positive-solute horizon with non-zero stored cementation.
    baseState.activeUnitCount[2U] = 1U;
    baseState.layers[0U].dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[2U] = 90.0;
    baseState.layers[0U].cementationFraction[2U] = 0.65F;
    // Column 3: activeCount == 2, both horizons zero-thickness with non-zero stored cementation.
    baseState.activeUnitCount[3U] = 2U;
    baseState.layers[0U].cementationFraction[3U] = 0.90F;
    baseState.layers[1U].cementationFraction[3U] = 0.85F;
    // Columns 4..11: positive-thickness crystalline and sedimentary mixes.
    for (std::uint32_t columnIndex = 4U; columnIndex < columnCount; ++columnIndex) {
        baseState.activeUnitCount[columnIndex] = (columnIndex % 2U == 0U) ? 1U : 2U;
        baseState.layers[0U].maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = 3.0e6;
        baseState.layers[0U].cementationFraction[columnIndex] = 0.82F;
        if (baseState.activeUnitCount[columnIndex] == 2U) {
            baseState.layers[1U].felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = 5.0e5;
            baseState.layers[1U].coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] = 5.0e5;
            baseState.layers[1U].porosityFraction[columnIndex] = 0.22F;
            baseState.layers[1U].cementationFraction[columnIndex] = 0.35F;
        }
    }

    auto singleState = baseState;
    auto rangeState = baseState;
    auto refreshOnlyState = baseState;
    DerivedOutputFixture singleOutputs(columnCount);
    DerivedOutputFixture rangeOutputs(columnCount);
    const auto singleBuffers = singleOutputs.buffers();
    const auto rangeBuffers = rangeOutputs.buffers();
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedForColumn(singleState, columnIndex, singleBuffers);
    }
    columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRange(rangeState, 0U, columnCount, rangeBuffers);
    columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(refreshOnlyState, 0U, columnCount);

    bool zeroThicknessCementationIsZero = true;
    for (const std::uint32_t emptyColumn : {0U, 1U, 2U, 3U}) {
        const auto summary =
            columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(baseState, emptyColumn, 360.0);
        if (summary.exposedCementationFraction != 0.0F || summary.exposedBrittleDamageFraction != 0.0F ||
            singleState.exposedSurface.exposedCementationFraction[emptyColumn] != 0.0F ||
            rangeState.exposedSurface.exposedCementationFraction[emptyColumn] != 0.0F ||
            refreshOnlyState.exposedSurface.exposedCementationFraction[emptyColumn] != 0.0F) {
            zeroThicknessCementationIsZero = false;
        }
    }

    const bool exactExposedParity =
        exposedSurfaceBitwiseEqual(singleState.exposedSurface, rangeState.exposedSurface) &&
        exposedSurfaceBitwiseEqual(singleState.exposedSurface, refreshOnlyState.exposedSurface);

    requireSimulationCondition(
        failures, zeroThicknessCementationIsZero && exactExposedParity,
        "exposedCementationFraction matches bitwise across single-column, range/SIMD, and exposed-surface refresh");
}

} // namespace

void runColumnStratigraphyDerivedParityChecks(int& failures) {
    checkZeroSolidPositiveSoluteVectorizedAndScalarParity(failures);
    checkExposedCementationSingleVersusRangeAndRefreshParity(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
