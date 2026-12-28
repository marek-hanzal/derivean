#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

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
        const StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, readIndex);
        const double totalMass = computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(unit) +
                                 std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        if (totalMass > 0.0) {
            if (writeIndex != readIndex) {
                writeStratigraphicHorizonUnit(state, columnIndex, writeIndex, unit);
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
        const double removedFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter * takeFraction;

        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter -= removedMafic;
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter -= removedFelsic;
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter -= removedCoarse;
        unit.fineClasticMassPerAreaKilogramsPerSquareMeter -= removedFine;
        unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter -= removedCarbonate;
        unit.evaporiteMassPerAreaKilogramsPerSquareMeter -= removedEvaporite;
        unit.surfaceIronMassPerAreaKilogramsPerSquareMeter -= removedIron;
        unit.poreFluidMassPerAreaKilogramsPerSquareMeter -= removedFluid;
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);

        result.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter += removedMafic;
        result.removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter += removedFelsic;
        result.removedCoarseClasticMassPerAreaKilogramsPerSquareMeter += removedCoarse;
        result.removedFineClasticMassPerAreaKilogramsPerSquareMeter += removedFine;
        result.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += removedCarbonate;
        result.removedEvaporiteMassPerAreaKilogramsPerSquareMeter += removedEvaporite;
        result.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter += removedIron;
        result.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter += removedFluid;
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

double removeExplicitConstituentsTopDownFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex, double removedMaficPerArea, double removedFelsicPerArea,
    double removedCoarsePerArea, double removedFinePerArea, double removedCarbonatePerArea,
    double removedEvaporitePerArea, double removedIronPerArea, bool markErosionHiatus) noexcept {
    if (columnIndex >= state.activeUnitCount.size()) {
        return 0.0;
    }
    double remainingMafic = std::max(0.0, removedMaficPerArea);
    double remainingFelsic = std::max(0.0, removedFelsicPerArea);
    double remainingCoarse = std::max(0.0, removedCoarsePerArea);
    double remainingFine = std::max(0.0, removedFinePerArea);
    double remainingCarbonate = std::max(0.0, removedCarbonatePerArea);
    double remainingEvaporite = std::max(0.0, removedEvaporitePerArea);
    double remainingIron = std::max(0.0, removedIronPerArea);
    double liberatedPoreFluidPerArea = 0.0;
    bool removedAnything = false;

    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (int pass = 0; pass < 2; ++pass) {
        const bool preserveUnremovedClastics = (pass == 0);
        for (std::uint32_t reverseSlot = activeCount; reverseSlot > 0U; --reverseSlot) {
            if (!(remainingMafic > 0.0) && !(remainingFelsic > 0.0) && !(remainingCoarse > 0.0) &&
                !(remainingFine > 0.0) && !(remainingCarbonate > 0.0) && !(remainingEvaporite > 0.0) &&
                !(remainingIron > 0.0)) {
                break;
            }
            const std::uint32_t unitIndex = reverseSlot - 1U;
            StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
            const double beforeSolidMass = computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(unit);
            const double takeCoarse = std::min(unit.coarseClasticMassPerAreaKilogramsPerSquareMeter, remainingCoarse);
            const double takeFine = std::min(unit.fineClasticMassPerAreaKilogramsPerSquareMeter, remainingFine);
            double takeMafic = std::min(unit.maficSilicateMassPerAreaKilogramsPerSquareMeter, remainingMafic);
            double takeFelsic = std::min(unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter, remainingFelsic);
            if (preserveUnremovedClastics && (takeMafic + takeFelsic) > 0.0) {
                const double unitSilicate = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                            unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
                const double retainedUnitClastic =
                    std::max(0.0, (unit.coarseClasticMassPerAreaKilogramsPerSquareMeter - takeCoarse) +
                                      (unit.fineClasticMassPerAreaKilogramsPerSquareMeter - takeFine));
                const double maximumSilicateTakeWithoutCannibalizingClastics =
                    std::max(0.0, unitSilicate - retainedUnitClastic);
                const double requestedSilicateTake = takeMafic + takeFelsic;
                if (requestedSilicateTake > maximumSilicateTakeWithoutCannibalizingClastics) {
                    const double scale = maximumSilicateTakeWithoutCannibalizingClastics / requestedSilicateTake;
                    takeMafic *= scale;
                    takeFelsic *= scale;
                }
            }
            const double takeCarbonate =
                std::min(unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, remainingCarbonate);
            const double takeEvaporite = std::min(unit.evaporiteMassPerAreaKilogramsPerSquareMeter, remainingEvaporite);
            const double takeIron = std::min(unit.surfaceIronMassPerAreaKilogramsPerSquareMeter, remainingIron);

            unit.maficSilicateMassPerAreaKilogramsPerSquareMeter -= takeMafic;
            unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter -= takeFelsic;
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter -= takeCoarse;
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter -= takeFine;
            unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter -= takeCarbonate;
            unit.evaporiteMassPerAreaKilogramsPerSquareMeter -= takeEvaporite;
            unit.surfaceIronMassPerAreaKilogramsPerSquareMeter -= takeIron;
            remainingMafic = std::max(0.0, remainingMafic - takeMafic);
            remainingFelsic = std::max(0.0, remainingFelsic - takeFelsic);
            remainingCoarse = std::max(0.0, remainingCoarse - takeCoarse);
            remainingFine = std::max(0.0, remainingFine - takeFine);
            remainingCarbonate = std::max(0.0, remainingCarbonate - takeCarbonate);
            remainingEvaporite = std::max(0.0, remainingEvaporite - takeEvaporite);
            remainingIron = std::max(0.0, remainingIron - takeIron);

            const double removedSolid = takeMafic + takeFelsic +
                                        takeCarbonate * stoichiometricCarbonateMassPerCarbonDioxideMass +
                                        takeEvaporite + takeIron;
            if (removedSolid > 0.0) {
                removedAnything = true;
                if (beforeSolidMass > 0.0 && unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                    const double fluidReleaseFraction = std::clamp(removedSolid / beforeSolidMass, 0.0, 1.0);
                    const double releasedFluid =
                        unit.poreFluidMassPerAreaKilogramsPerSquareMeter * fluidReleaseFraction;
                    unit.poreFluidMassPerAreaKilogramsPerSquareMeter -= releasedFluid;
                    liberatedPoreFluidPerArea += releasedFluid;
                }
            }
            clampStratigraphicHorizonUnitInPlace(unit);
            writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
        }
        if (!(remainingMafic > 0.0) && !(remainingFelsic > 0.0)) {
            break;
        }
    }

    if (markErosionHiatus && removedAnything) {
        state.erosionHiatusPending[columnIndex] = 1U;
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return liberatedPoreFluidPerArea;
}

} // namespace derivean::simulation::columnStratigraphy
