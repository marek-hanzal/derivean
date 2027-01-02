#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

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

    const bool evaporiteOnlyRemoval = !(remainingMafic > 0.0) && !(remainingFelsic > 0.0) && !(remainingCoarse > 0.0) &&
                                      !(remainingFine > 0.0) && !(remainingCarbonate > 0.0) && !(remainingIron > 0.0) &&
                                      (remainingEvaporite > 0.0);
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    const int passLimit = evaporiteOnlyRemoval ? 1 : 2;
    for (int pass = 0; pass < passLimit; ++pass) {
        const bool preserveUnremovedClastics = (pass == 0);
        for (std::uint32_t reverseSlot = activeCount; reverseSlot > 0U; --reverseSlot) {
            if (!(remainingMafic > 0.0) && !(remainingFelsic > 0.0) && !(remainingCoarse > 0.0) &&
                !(remainingFine > 0.0) && !(remainingCarbonate > 0.0) && !(remainingEvaporite > 0.0) &&
                !(remainingIron > 0.0)) {
                break;
            }
            const std::uint32_t unitIndex = reverseSlot - 1U;
            auto& layer = state.layers[unitIndex];
            const double sourceEvaporite =
                std::max(0.0, layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            if (evaporiteOnlyRemoval && !(sourceEvaporite > 0.0)) {
                continue;
            }
            const double sourceMafic =
                std::max(0.0, layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double sourceFelsic =
                std::max(0.0, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double sourceCoarse =
                std::max(0.0, layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double sourceFine = std::max(0.0, layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double sourceCarbonate =
                std::max(0.0, layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double sourceIron = std::max(0.0, layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex]);

            const double takeCoarse = std::min(sourceCoarse, remainingCoarse);
            const double takeFine = std::min(sourceFine, remainingFine);
            double takeMafic = std::min(sourceMafic, remainingMafic);
            double takeFelsic = std::min(sourceFelsic, remainingFelsic);
            const double sourceSilicate = sourceMafic + sourceFelsic;
            if (preserveUnremovedClastics && (takeMafic + takeFelsic) > 0.0) {
                const double retainedUnitClastic = std::max(0.0, (sourceCoarse - takeCoarse) + (sourceFine - takeFine));
                const double maximumSilicateTakeWithoutCannibalizingClastics =
                    std::max(0.0, sourceSilicate - retainedUnitClastic);
                const double requestedSilicateTake = takeMafic + takeFelsic;
                if (requestedSilicateTake > maximumSilicateTakeWithoutCannibalizingClastics) {
                    const double scale = maximumSilicateTakeWithoutCannibalizingClastics / requestedSilicateTake;
                    takeMafic *= scale;
                    takeFelsic *= scale;
                }
            }
            const double takeCarbonate = std::min(sourceCarbonate, remainingCarbonate);
            const double takeEvaporite = std::min(sourceEvaporite, remainingEvaporite);
            const double takeIron = std::min(sourceIron, remainingIron);
            if (!(takeMafic > 0.0) && !(takeFelsic > 0.0) && !(takeCoarse > 0.0) && !(takeFine > 0.0) &&
                !(takeCarbonate > 0.0) && !(takeEvaporite > 0.0) && !(takeIron > 0.0)) {
                continue;
            }

            const double beforeSolidMass = sourceSilicate +
                                           sourceCarbonate * stoichiometricCarbonateMassPerCarbonDioxideMass +
                                           sourceEvaporite + sourceIron;
            const double nextMafic = std::max(0.0, sourceMafic - takeMafic);
            const double nextFelsic = std::max(0.0, sourceFelsic - takeFelsic);
            double nextCoarse = std::max(0.0, sourceCoarse - takeCoarse);
            double nextFine = std::max(0.0, sourceFine - takeFine);
            const double nextSilicate = nextMafic + nextFelsic;
            const double nextClastic = nextCoarse + nextFine;
            if (nextClastic > nextSilicate) {
                if (nextSilicate > 0.0) {
                    const double scale = nextSilicate / nextClastic;
                    nextCoarse = std::min(nextSilicate, nextCoarse * scale);
                    nextFine = std::max(0.0, std::min(nextFine * scale, nextSilicate - nextCoarse));
                } else {
                    nextCoarse = 0.0;
                    nextFine = 0.0;
                }
            }
            layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = nextMafic;
            layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] = nextFelsic;
            layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] = nextCoarse;
            layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] = nextFine;
            layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                std::max(0.0, sourceCarbonate - takeCarbonate);
            layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                std::max(0.0, sourceEvaporite - takeEvaporite);
            layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex] = std::max(0.0, sourceIron - takeIron);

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
                if (beforeSolidMass > 0.0 && layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] > 0.0) {
                    const double fluidReleaseFraction = std::clamp(removedSolid / beforeSolidMass, 0.0, 1.0);
                    const auto fluidPartition =
                        partitionLayerPoreFluidAndSolutesByRemovalFraction(layer, columnIndex, fluidReleaseFraction);
                    result.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                        fluidPartition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
                    result.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                        fluidPartition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
                    result.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                        fluidPartition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
                    result.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                        fluidPartition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
                }
            }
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
