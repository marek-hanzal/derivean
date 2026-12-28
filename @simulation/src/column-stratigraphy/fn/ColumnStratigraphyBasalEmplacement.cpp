#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

void emplaceBasalCrustIntoColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                             double addedMaficMassPerAreaKilogramsPerSquareMeter,
                                             double addedFelsicMassPerAreaKilogramsPerSquareMeter,
                                             float emplacementTimeGigayears,
                                             std::uint64_t causalHistoryEventIdentifier) noexcept {
    const double addedMafic = std::max(0.0, addedMaficMassPerAreaKilogramsPerSquareMeter);
    const double addedFelsic = std::max(0.0, addedFelsicMassPerAreaKilogramsPerSquareMeter);
    if ((!(addedMafic > 0.0) && !(addedFelsic > 0.0)) || columnIndex >= state.activeUnitCount.size() ||
        state.layers.empty()) {
        return;
    }

    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    StratigraphicHorizonUnit basalAddition{};
    basalAddition.maficSilicateMassPerAreaKilogramsPerSquareMeter = addedMafic;
    basalAddition.felsicSilicateMassPerAreaKilogramsPerSquareMeter = addedFelsic;
    basalAddition.porosityFraction = intrusiveCrystallineInitialPorosityFraction;
    basalAddition.cementationFraction = 1.0F;
    basalAddition.depositionTimeGigayears = std::max(0.0F, emplacementTimeGigayears);
    basalAddition.causalHistoryEventIdentifier = causalHistoryEventIdentifier;

    if (activeCount == 0U) {
        writeStratigraphicHorizonUnit(state, columnIndex, 0U, basalAddition);
        state.activeUnitCount[columnIndex] = 1U;
        return;
    }

    StratigraphicHorizonUnit basalUnit = readStratigraphicHorizonUnit(state, columnIndex, 0U);
    constexpr double minimumBasalFelsicSplitMassPerArea = 1.0;
    if (addedMafic == 0.0 && addedFelsic > 0.0 && isCrystallineDominatedUnit(basalUnit) &&
        basalUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter > 0.0 &&
        basalUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter == 0.0) {
        // Pure-felsic basal intrusion/spreading sits at the base of the continental felsic crust right above the
        // denser Moho mafic layer (unit 0), preserving right-side-up density stratification and hydrostatic moment.
        if (activeCount >= 2U) {
            const StratigraphicHorizonUnit secondUnit = readStratigraphicHorizonUnit(state, columnIndex, 1U);
            if (isCrystallineDominatedUnit(secondUnit) &&
                secondUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter > 0.0) {
                writeStratigraphicHorizonUnit(state, columnIndex, 1U,
                                              mergeStratigraphicHorizonUnits(secondUnit, basalAddition, true));
                return;
            }
        }
        if (addedFelsic >= minimumBasalFelsicSplitMassPerArea) {
            if (activeCount >= state.layers.size()) {
                mergeDeepestCompatibleHorizonPair(state, columnIndex);
            }
            const std::uint8_t currentCount = state.activeUnitCount[columnIndex];
            if (currentCount < state.layers.size()) {
                for (std::uint32_t shiftIndex = currentCount; shiftIndex > 1U; --shiftIndex) {
                    writeStratigraphicHorizonUnit(state, columnIndex, shiftIndex,
                                                  readStratigraphicHorizonUnit(state, columnIndex, shiftIndex - 1U));
                }
                writeStratigraphicHorizonUnit(state, columnIndex, 1U, basalAddition);
                state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(currentCount + 1U);
                return;
            }
        }
    }
    if (isCrystallineDominatedUnit(basalUnit)) {
        writeStratigraphicHorizonUnit(state, columnIndex, 0U,
                                      mergeStratigraphicHorizonUnits(basalUnit, basalAddition, true));
        return;
    }

    // If unit 0 is sedimentary, prepend the crystalline underplate cleanly at index 0 so Moho stays crystalline.
    if (activeCount >= state.layers.size()) {
        mergeDeepestCompatibleHorizonPair(state, columnIndex);
    }
    const std::uint8_t currentCount = state.activeUnitCount[columnIndex];
    if (currentCount < state.layers.size()) {
        for (std::uint32_t shiftIndex = currentCount; shiftIndex > 0U; --shiftIndex) {
            writeStratigraphicHorizonUnit(state, columnIndex, shiftIndex,
                                          readStratigraphicHorizonUnit(state, columnIndex, shiftIndex - 1U));
        }
        writeStratigraphicHorizonUnit(state, columnIndex, 0U, basalAddition);
        state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(currentCount + 1U);
    } else {
        writeStratigraphicHorizonUnit(state, columnIndex, 0U,
                                      mergeStratigraphicHorizonUnits(basalAddition, basalUnit, false));
    }
}

void convertBasalMaficToFelsicInColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                   double removedMaficMassPerAreaKilogramsPerSquareMeter,
                                                   double addedFelsicMassPerAreaKilogramsPerSquareMeter,
                                                   float conversionTimeGigayears) noexcept {
    double remainingMaficToRemove = std::max(0.0, removedMaficMassPerAreaKilogramsPerSquareMeter);
    const double addedFelsic = std::max(0.0, addedFelsicMassPerAreaKilogramsPerSquareMeter);
    if (columnIndex >= state.activeUnitCount.size() || state.layers.empty()) {
        return;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount && remainingMaficToRemove > 0.0; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        if (!(unit.maficSilicateMassPerAreaKilogramsPerSquareMeter > 0.0)) {
            continue;
        }
        const double take = std::min(unit.maficSilicateMassPerAreaKilogramsPerSquareMeter, remainingMaficToRemove);
        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, unit.maficSilicateMassPerAreaKilogramsPerSquareMeter - take);
        remainingMaficToRemove -= take;
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    if (addedFelsic > 0.0) {
        emplaceBasalCrustIntoColumnStratigraphy(state, columnIndex, 0.0, addedFelsic, conversionTimeGigayears, 0U);
    }
}

} // namespace derivean::simulation::columnStratigraphy
