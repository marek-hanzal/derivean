#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

void compactEmptyStratigraphicHorizons(ColumnStratigraphyState& state, std::size_t columnIndex) noexcept {
    if (columnIndex >= state.activeUnitCount.size() || state.layers.empty()) {
        return;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    std::uint32_t writeIndex = 0U;
    for (std::uint32_t readIndex = 0U; readIndex < activeCount; ++readIndex) {
        const auto& layer = state.layers[readIndex];
        const bool hasMass = layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0 ||
                             layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0;
        if (hasMass) {
            if (writeIndex != readIndex) {
                writeStratigraphicHorizonUnit(state, columnIndex, writeIndex,
                                              readStratigraphicHorizonUnit(state, columnIndex, readIndex));
            }
            ++writeIndex;
        }
    }
    for (std::uint32_t clearIndex = writeIndex; clearIndex < activeCount; ++clearIndex) {
        clearStratigraphicHorizonSlot(state, columnIndex, clearIndex);
    }
    state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(writeIndex);
}

TopDownSilicateCompositionSplit previewTopDownSilicateCompositionSplit(
    const ColumnStratigraphyState& state, std::size_t columnIndex,
    double requestedSilicateMassPerAreaKilogramsPerSquareMeter) noexcept {
    TopDownSilicateCompositionSplit split{};
    double remaining = std::max(0.0, requestedSilicateMassPerAreaKilogramsPerSquareMeter);
    if (!(remaining > 0.0) || columnIndex >= state.activeUnitCount.size()) {
        return split;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t reverseSlot = activeCount; reverseSlot > 0U && remaining > 0.0; --reverseSlot) {
        const StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, reverseSlot - 1U);
        const double unitSilicate = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                    unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        if (!(unitSilicate > 0.0)) {
            continue;
        }
        const double take = std::min(unitSilicate, remaining);
        const double fraction = std::clamp(take / unitSilicate, 0.0, 1.0);
        split.maficSilicateMassPerAreaKilogramsPerSquareMeter +=
            unit.maficSilicateMassPerAreaKilogramsPerSquareMeter * fraction;
        split.felsicSilicateMassPerAreaKilogramsPerSquareMeter +=
            unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter * fraction;
        split.coarseClasticMassPerAreaKilogramsPerSquareMeter +=
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter * fraction;
        split.fineClasticMassPerAreaKilogramsPerSquareMeter +=
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter * fraction;
        remaining -= take;
    }
    return split;
}

StratigraphicExcavationResult excavateColumnStratigraphyTopDown(
    ColumnStratigraphyState& state, std::size_t columnIndex, double requestedSilicateMassPerAreaKilogramsPerSquareMeter,
    bool excavateSurfaceIron, bool markErosionHiatus, double maximumCarbonateRemovalFraction) noexcept {
    StratigraphicExcavationResult result{};
    double remainingSilicate = std::max(0.0, requestedSilicateMassPerAreaKilogramsPerSquareMeter);
    if (!(remainingSilicate > 0.0) || columnIndex >= state.activeUnitCount.size()) {
        return result;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    const double clampedCarbonateCap = std::clamp(maximumCarbonateRemovalFraction, 0.0, 1.0);

    for (std::uint32_t reverseSlot = activeCount; reverseSlot > 0U && remainingSilicate > 0.0; --reverseSlot) {
        const std::uint32_t unitIndex = reverseSlot - 1U;
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        const auto properties = evaluateHorizonPhysicalProperties(unit);
        const double unitSilicate = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                    unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        if (!(unitSilicate > 0.0) && !(properties.solidBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
            continue;
        }
        double takeFraction = 0.0;
        if (unitSilicate > 0.0) {
            const double takeSilicate = std::min(unitSilicate, remainingSilicate);
            takeFraction = std::clamp(takeSilicate / unitSilicate, 0.0, 1.0);
            remainingSilicate -= takeSilicate;
        } else {
            const double nonSilicateMass = properties.solidBulkMassPerAreaKilogramsPerSquareMeter;
            takeFraction = std::clamp(remainingSilicate / std::max(nonSilicateMass, 1.0), 0.0, 1.0);
            remainingSilicate = std::max(0.0, remainingSilicate - nonSilicateMass * takeFraction);
        }
        const double carbonateFraction = std::min(takeFraction, clampedCarbonateCap);
        const double removedMafic = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter * takeFraction;
        const double removedFelsic = unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter * takeFraction;
        const double removedCoarse = unit.coarseClasticMassPerAreaKilogramsPerSquareMeter * takeFraction;
        const double removedFine = unit.fineClasticMassPerAreaKilogramsPerSquareMeter * takeFraction;
        const double removedCarbonate =
            unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * carbonateFraction;
        const double removedEvaporite = unit.evaporiteMassPerAreaKilogramsPerSquareMeter * takeFraction;
        const double removedIron =
            excavateSurfaceIron ? (unit.surfaceIronMassPerAreaKilogramsPerSquareMeter * takeFraction) : 0.0;
        const auto fluidPartition = partitionUnitPoreFluidAndSolutesByRemovalFraction(unit, takeFraction);

        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter -= removedMafic;
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter -= removedFelsic;
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter -= removedCoarse;
        unit.fineClasticMassPerAreaKilogramsPerSquareMeter -= removedFine;
        unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter -= removedCarbonate;
        unit.evaporiteMassPerAreaKilogramsPerSquareMeter -= removedEvaporite;
        unit.surfaceIronMassPerAreaKilogramsPerSquareMeter -= removedIron;
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);

        result.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter += removedMafic;
        result.removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter += removedFelsic;
        result.removedCoarseClasticMassPerAreaKilogramsPerSquareMeter += removedCoarse;
        result.removedFineClasticMassPerAreaKilogramsPerSquareMeter += removedFine;
        result.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += removedCarbonate;
        result.removedEvaporiteMassPerAreaKilogramsPerSquareMeter += removedEvaporite;
        result.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter += removedIron;
        result.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
            fluidPartition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
        result.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
            fluidPartition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
        result.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
            fluidPartition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
        result.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
            fluidPartition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
        result.excavatedBulkThicknessMeters += properties.bulkThicknessMeters * takeFraction;
        if (takeFraction >= 1.0 - 1.0e-12) {
            result.strippedAtLeastOneFullUnit = true;
        }
    }

    if (markErosionHiatus && result.excavatedBulkThicknessMeters > 0.0) {
        state.erosionHiatusPending[columnIndex] = 1U;
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return result;
}

} // namespace derivean::simulation::columnStratigraphy
