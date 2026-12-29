#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

void accumulateReleasedPoreFluidAndSolutes(const PoreFluidSolutePartitionResult& fluidPartition,
                                           BasalRemovalVolatileOutput& output) noexcept {
    output.removedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
        fluidPartition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
    output.removedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
        fluidPartition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    output.removedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
        fluidPartition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    output.removedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
        fluidPartition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
}

void removeProportionalPoreFluidAndSolutes(StratigraphicHorizonUnit& unit, double removalFraction,
                                           BasalRemovalVolatileOutput& output) noexcept {
    if (!(removalFraction > 0.0) || !(unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return;
    }
    accumulateReleasedPoreFluidAndSolutes(partitionUnitPoreFluidAndSolutesByRemovalFraction(unit, removalFraction),
                                          output);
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
        const auto& layer = state.layers[unitIndex];
        const double felsic = layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
        if (!(felsic > 0.0)) {
            continue;
        }
        const double silicate = layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] + felsic;
        const double clastic = layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] +
                               layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
        if (silicate > clastic) {
            const double crystallineFraction = std::clamp((silicate - clastic) / silicate, 0.0, 1.0);
            total += felsic * crystallineFraction;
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
    if (maficRetention == 1.0 && felsicRetention == 1.0 && volatileRemoval == 0.0 && surfaceIronRemoval == 0.0) {
        return output;
    }
    const auto removeConstituentFraction = [](double& massField, double fraction, double& removedOut) noexcept {
        if (massField > 0.0) {
            const double removedMass = massField * fraction;
            massField = std::max(0.0, massField - removedMass);
            removedOut += removedMass;
        }
    };
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    bool anyPotentiallyEmpty = false;
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        auto& layer = state.layers[unitIndex];
        const double mafic =
            std::max(0.0, layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] * maficRetention);
        const double felsic =
            std::max(0.0, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] * felsicRetention);
        layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = mafic;
        layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = felsic;

        double coarse =
            std::max(0.0, layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] * volatileRetention);
        double fine =
            std::max(0.0, layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] * volatileRetention);
        const double totalSilicate = mafic + felsic;
        const double totalClastic = coarse + fine;
        if (totalClastic > totalSilicate) {
            const double scale = totalSilicate > 0.0 ? (totalSilicate / totalClastic) : 0.0;
            coarse = std::min(totalSilicate, coarse * scale);
            fine = std::max(0.0, std::min(fine * scale, totalSilicate - coarse));
        }
        layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] = coarse;
        layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] = fine;

        if (volatileRemoval > 0.0) {
            removeConstituentFraction(layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex], volatileRemoval,
                                      output.removedEvaporiteMassPerAreaKilogramsPerSquareMeter);
            removeConstituentFraction(layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex],
                                      volatileRemoval,
                                      output.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
            if (layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0) {
                accumulateReleasedPoreFluidAndSolutes(
                    partitionLayerPoreFluidAndSolutesByRemovalFraction(layer, columnIndex, volatileRemoval), output);
            }
        }
        if (surfaceIronRemoval > 0.0) {
            removeConstituentFraction(layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex],
                                      surfaceIronRemoval, output.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter);
        }
        if (!(mafic > 0.0) && !(felsic > 0.0)) {
            anyPotentiallyEmpty = true;
        }
    }
    if (anyPotentiallyEmpty) {
        compactEmptyStratigraphicHorizons(state, columnIndex);
    }
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
