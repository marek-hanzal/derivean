#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

ExplicitConstituentRemovalResult removeExplicitConstituentsTopDownFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex, double removedMaficPerArea, double removedFelsicPerArea,
    double removedCoarsePerArea, double removedFinePerArea, double removedCarbonatePerArea,
    double removedEvaporitePerArea, double removedIronPerArea, bool markErosionHiatus) noexcept {
    ExplicitConstituentRemovalResult result{};
    if (columnIndex >= state.activeUnitCount.size()) {
        return result;
    }
    double remainingMafic = std::max(0.0, removedMaficPerArea);
    double remainingFelsic = std::max(0.0, removedFelsicPerArea);
    double remainingCoarse = std::max(0.0, removedCoarsePerArea);
    double remainingFine = std::max(0.0, removedFinePerArea);
    double remainingCarbonate = std::max(0.0, removedCarbonatePerArea);
    double remainingEvaporite = std::max(0.0, removedEvaporitePerArea);
    double remainingIron = std::max(0.0, removedIronPerArea);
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

            result.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter += takeMafic;
            result.removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter += takeFelsic;
            result.removedCoarseClasticMassPerAreaKilogramsPerSquareMeter += takeCoarse;
            result.removedFineClasticMassPerAreaKilogramsPerSquareMeter += takeFine;
            result.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += takeCarbonate;
            result.removedEvaporiteMassPerAreaKilogramsPerSquareMeter += takeEvaporite;
            result.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter += takeIron;

            const double removedSolid = takeMafic + takeFelsic +
                                        takeCarbonate * stoichiometricCarbonateMassPerCarbonDioxideMass +
                                        takeEvaporite + takeIron;
            if (removedSolid > 0.0) {
                removedAnything = true;
                if (beforeSolidMass > 0.0 && unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                    const double fluidReleaseFraction = std::clamp(removedSolid / beforeSolidMass, 0.0, 1.0);
                    const double releasedFluid =
                        unit.poreFluidMassPerAreaKilogramsPerSquareMeter * fluidReleaseFraction;
                    const double remainingFluid =
                        std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter - releasedFluid);
                    const double soluteReleaseFraction = remainingFluid > 0.0 ? fluidReleaseFraction : 1.0;
                    const double releasedCarbSolute =
                        unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                    const double releasedSilSolute =
                        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                    const double releasedSaltSolute =
                        unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * soluteReleaseFraction;
                    unit.poreFluidMassPerAreaKilogramsPerSquareMeter = remainingFluid;
                    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = std::max(
                        0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter - releasedCarbSolute);
                    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = std::max(
                        0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter - releasedSilSolute);
                    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = std::max(
                        0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter - releasedSaltSolute);
                    result.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter += releasedFluid;
                    result.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter += releasedCarbSolute;
                    result.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter += releasedSilSolute;
                    result.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter += releasedSaltSolute;
                    syncStratigraphicUnitSoluteFractionsFromMasses(unit);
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
    return result;
}

} // namespace derivean::simulation::columnStratigraphy
