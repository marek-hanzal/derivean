#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

void removeProportionalPoreFluidAndSolutes(StratigraphicHorizonUnit& unit, double removalFraction,
                                           BasalRemovalVolatileOutput& output) noexcept {
    if (!(removalFraction > 0.0) || !(unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return;
    }
    const double clampedFraction = std::clamp(removalFraction, 0.0, 1.0);
    const double removedFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter * clampedFraction;
    const double remainingFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter - removedFluid);
    const double soluteFraction = remainingFluid > 0.0 ? clampedFraction : 1.0;
    const double removedCarbSolute = unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * soluteFraction;
    const double removedSilSolute =
        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * soluteFraction;
    const double removedSaltSolute = unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * soluteFraction;
    unit.poreFluidMassPerAreaKilogramsPerSquareMeter = remainingFluid;
    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter - removedCarbSolute);
    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter - removedSilSolute);
    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter - removedSaltSolute);
    output.removedPoreFluidMassPerAreaKilogramsPerSquareMeter += removedFluid;
    output.removedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter += removedCarbSolute;
    output.removedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter += removedSilSolute;
    output.removedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter += removedSaltSolute;
    syncStratigraphicUnitSoluteFractionsFromMasses(unit);
}

} // namespace

double computeAvailableCrystallineFelsicMassPerAreaKilogramsPerSquareMeter(const ColumnStratigraphyState& state,
                                                                           std::size_t columnIndex) noexcept {
    if (columnIndex >= state.activeUnitCount.size()) {
        return 0.0;
    }
    double total = 0.0;
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        const double silicate = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        const double clastic =
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter + unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        if (silicate > clastic && unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter > 0.0) {
            const double crystallineFraction = std::clamp((silicate - clastic) / silicate, 0.0, 1.0);
            total += unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter * crystallineFraction;
        }
    }
    return total;
}

double withdrawBasalFelsicFromColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                 double requestedFelsicMassPerAreaKilogramsPerSquareMeter) noexcept {
    double remaining = std::max(0.0, requestedFelsicMassPerAreaKilogramsPerSquareMeter);
    if (!(remaining > 0.0) || columnIndex >= state.activeUnitCount.size()) {
        return 0.0;
    }
    double totalRemoved = 0.0;
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount && remaining > 0.0; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        const double silicate = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        const double clastic =
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter + unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        const double availableCrystallineFelsic =
            std::min(unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter, std::max(0.0, silicate - clastic));
        if (!(availableCrystallineFelsic > 0.0)) {
            continue;
        }
        const double take = std::min(availableCrystallineFelsic, remaining);
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter -= take;
        remaining -= take;
        totalRemoved += take;
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount && remaining > 0.0; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        if (!(unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter > 0.0)) {
            continue;
        }
        const double take = std::min(unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter, remaining);
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter -= take;
        remaining -= take;
        totalRemoved += take;
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return totalRemoved;
}

BasalRemovalVolatileOutput removeBasalDelaminatedMaficFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    double removedMaficMassPerAreaKilogramsPerSquareMeter) noexcept {
    BasalRemovalVolatileOutput output{};
    double remainingMafic = std::max(0.0, removedMaficMassPerAreaKilogramsPerSquareMeter);
    if (!(remainingMafic > 0.0) || columnIndex >= state.activeUnitCount.size()) {
        return output;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount && remainingMafic > 0.0; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        if (!(unit.maficSilicateMassPerAreaKilogramsPerSquareMeter > 0.0)) {
            continue;
        }
        const double beforeSolid = computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(unit);
        const double takeMafic = std::min(unit.maficSilicateMassPerAreaKilogramsPerSquareMeter, remainingMafic);
        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter -= takeMafic;
        remainingMafic -= takeMafic;
        if (beforeSolid > 0.0) {
            const double removedShare = std::clamp(takeMafic / beforeSolid, 0.0, 1.0);
            removeProportionalPoreFluidAndSolutes(unit, removedShare, output);
            if (unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0) {
                const double takeCarbonate =
                    unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * removedShare;
                unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter -= takeCarbonate;
                output.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += takeCarbonate;
            }
            if (unit.evaporiteMassPerAreaKilogramsPerSquareMeter > 0.0) {
                const double takeEvaporite = unit.evaporiteMassPerAreaKilogramsPerSquareMeter * removedShare;
                unit.evaporiteMassPerAreaKilogramsPerSquareMeter -= takeEvaporite;
                output.removedEvaporiteMassPerAreaKilogramsPerSquareMeter += takeEvaporite;
            }
        }
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return output;
}

BasalRemovalVolatileOutput removeBasalSurfaceIronFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    double requestedSurfaceIronMassPerAreaKilogramsPerSquareMeter) noexcept {
    BasalRemovalVolatileOutput output{};
    double remainingIron = std::max(0.0, requestedSurfaceIronMassPerAreaKilogramsPerSquareMeter);
    if (!(remainingIron > 0.0) || columnIndex >= state.activeUnitCount.size()) {
        return output;
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount && remainingIron > 0.0; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        if (!(unit.surfaceIronMassPerAreaKilogramsPerSquareMeter > 0.0)) {
            continue;
        }
        const double beforeSolid = computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(unit);
        const double takeIron = std::min(unit.surfaceIronMassPerAreaKilogramsPerSquareMeter, remainingIron);
        unit.surfaceIronMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, unit.surfaceIronMassPerAreaKilogramsPerSquareMeter - takeIron);
        remainingIron = std::max(0.0, remainingIron - takeIron);
        output.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter += takeIron;
        if (beforeSolid > 0.0) {
            removeProportionalPoreFluidAndSolutes(unit, takeIron / beforeSolid, output);
        }
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return output;
}

BasalRemovalVolatileOutput recycleSubductedColumnStratigraphyFraction(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficRemovedFraction, double felsicRemovedFraction,
    double volatileRemovedFraction, double surfaceIronRemovedFraction) noexcept {
    BasalRemovalVolatileOutput output{};
    if (columnIndex >= state.activeUnitCount.size()) {
        return output;
    }
    const double maficRetention = std::clamp(1.0 - maficRemovedFraction, 0.0, 1.0);
    const double felsicRetention = std::clamp(1.0 - felsicRemovedFraction, 0.0, 1.0);
    const double volatileRemoval = std::clamp(volatileRemovedFraction, 0.0, 1.0);
    const double volatileRetention = 1.0 - volatileRemoval;
    const double surfaceIronRemoval = std::clamp(surfaceIronRemovedFraction, 0.0, 1.0);
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        StratigraphicHorizonUnit unit = readStratigraphicHorizonUnit(state, columnIndex, unitIndex);
        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter *= maficRetention;
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter *= felsicRetention;
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter *= volatileRetention;
        unit.fineClasticMassPerAreaKilogramsPerSquareMeter *= volatileRetention;
        if (unit.evaporiteMassPerAreaKilogramsPerSquareMeter > 0.0 && volatileRemoval > 0.0) {
            const double removedEvaporite = unit.evaporiteMassPerAreaKilogramsPerSquareMeter * volatileRemoval;
            unit.evaporiteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, unit.evaporiteMassPerAreaKilogramsPerSquareMeter - removedEvaporite);
            output.removedEvaporiteMassPerAreaKilogramsPerSquareMeter += removedEvaporite;
        }
        if (unit.surfaceIronMassPerAreaKilogramsPerSquareMeter > 0.0 && surfaceIronRemoval > 0.0) {
            const double removedIron = unit.surfaceIronMassPerAreaKilogramsPerSquareMeter * surfaceIronRemoval;
            unit.surfaceIronMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, unit.surfaceIronMassPerAreaKilogramsPerSquareMeter - removedIron);
            output.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter += removedIron;
        }
        if (unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0 && volatileRemoval > 0.0) {
            const double removedCarbonate =
                unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * volatileRemoval;
            unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter - removedCarbonate);
            output.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += removedCarbonate;
        }
        removeProportionalPoreFluidAndSolutes(unit, volatileRemoval, output);
        clampStratigraphicHorizonUnitInPlace(unit);
        writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, unit);
    }
    compactEmptyStratigraphicHorizons(state, columnIndex);
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
