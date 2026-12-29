#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

struct ImpactExcavatedEjectaTotals {
    double felsicMassKilograms = 0.0;
    double basaltMassKilograms = 0.0;
    double ironMassKilograms = 0.0;
    double energyJoules = 0.0;
    double coarseMassKilograms = 0.0;
    double fineMassKilograms = 0.0;
    double carbonateMassKilograms = 0.0;
    double evaporiteMassKilograms = 0.0;
};

void depositExcavatedImpactEjectaAndProjectile(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                               const ProjectileMaterialComposition& projectileMaterial,
                                               double solidAccretedMassKilograms, double solidIncomingEnthalpyJoules,
                                               const ImpactExcavatedEjectaTotals& excavatedTotals,
                                               double positiveDepositWeightSum, std::size_t lastPositiveIndex,
                                               double accretionWeightSum,
                                               const ColumnImpactApplicationWorkspace& workspace) {
    double remainingFelsic = excavatedTotals.felsicMassKilograms;
    double remainingBasalt = excavatedTotals.basaltMassKilograms;
    double remainingIron = excavatedTotals.ironMassKilograms;
    double remainingEnergy = excavatedTotals.energyJoules;
    double remainingCoarse = excavatedTotals.coarseMassKilograms;
    double remainingFine = excavatedTotals.fineMassKilograms;
    double remainingCarbonate = excavatedTotals.carbonateMassKilograms;
    double remainingEvaporite = excavatedTotals.evaporiteMassKilograms;

    const auto ambientSoluteRatios = planetColumns::computeAmbientSurfaceSoluteRatios(columns);
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange ejectaSoluteExchange{};
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (!(deltaMeters > 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = workspace.quadratureCells[entry];
        const bool isLast = (entry == lastPositiveIndex);
        const double share =
            (deltaMeters * workspace.quadratureCellAreasSquareMeters[entry]) / positiveDepositWeightSum;
        const double addFelsic =
            isLast ? remainingFelsic : std::min(remainingFelsic, excavatedTotals.felsicMassKilograms * share);
        const double addBasalt =
            isLast ? remainingBasalt : std::min(remainingBasalt, excavatedTotals.basaltMassKilograms * share);
        const double addIron =
            isLast ? remainingIron : std::min(remainingIron, excavatedTotals.ironMassKilograms * share);
        const double addEnergy =
            isLast ? remainingEnergy : std::min(remainingEnergy, excavatedTotals.energyJoules * share);
        const double addCoarse =
            isLast ? remainingCoarse : std::min(remainingCoarse, excavatedTotals.coarseMassKilograms * share);
        const double addFine =
            isLast ? remainingFine : std::min(remainingFine, excavatedTotals.fineMassKilograms * share);
        const double addCarbonate =
            isLast ? remainingCarbonate : std::min(remainingCarbonate, excavatedTotals.carbonateMassKilograms * share);
        const double addEvaporite =
            isLast ? remainingEvaporite : std::min(remainingEvaporite, excavatedTotals.evaporiteMassKilograms * share);
        remainingFelsic -= addFelsic;
        remainingBasalt -= addBasalt;
        remainingIron -= addIron;
        remainingEnergy -= addEnergy;
        remainingCoarse -= addCoarse;
        remainingFine -= addFine;
        remainingCarbonate -= addCarbonate;
        remainingEvaporite -= addEvaporite;

        const double receiverArea = std::max(workspace.quadratureCellAreasSquareMeters[entry], 1.0);
        const double inverseReceiverArea = 1.0 / receiverArea;
        const double priorFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex,
                                                                                        inverseReceiverArea);
        const double unfrozenWaterMass =
            std::max(0.0, columns.waterMassKilograms[cellIndex] - columns.surfaceIceMassKilograms[cellIndex]);
        const double unfrozenWaterPerArea = unfrozenWaterMass * inverseReceiverArea;
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.maficSilicateMassPerAreaKilogramsPerSquareMeter = addBasalt * inverseReceiverArea;
        request.felsicSilicateMassPerAreaKilogramsPerSquareMeter = addFelsic * inverseReceiverArea;
        request.coarseClasticMassPerAreaKilogramsPerSquareMeter = addCoarse * inverseReceiverArea;
        request.fineClasticMassPerAreaKilogramsPerSquareMeter = addFine * inverseReceiverArea;
        request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = addCarbonate * inverseReceiverArea;
        request.evaporiteMassPerAreaKilogramsPerSquareMeter = addEvaporite * inverseReceiverArea;
        request.surfaceIronMassPerAreaKilogramsPerSquareMeter = addIron * inverseReceiverArea;
        request.initialPorosityFraction = 0.25F;
        request.initialCementationFraction = 0.0F;
        request.forceUnconformityBoundary = true;
        request.subaqueousDeposition = (unfrozenWaterMass > 0.0);
        request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = unfrozenWaterPerArea;
        request.availableSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.carbonateSolutePerWaterMass;
        request.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.silicaSolutePerWaterMass;
        request.availableSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.haliteSaltPerWaterMass;
        const auto deposition =
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
        if (deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter > 0.0) {
            planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(
                columns, cellIndex, deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter * receiverArea);
        }
        ejectaSoluteExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
            .dissolvedCarbonateSoluteMassKilograms =
                -deposition.withdrawnSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter * receiverArea,
            .dissolvedSilicaSoluteMassKilograms =
                -deposition.withdrawnSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter * receiverArea,
            .dissolvedHaliteSaltMassKilograms =
                -deposition.withdrawnSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter * receiverArea,
        });
        columns.crustInternalEnergyJoules[cellIndex] += addEnergy;
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
        const double updatedFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex,
                                                                                        inverseReceiverArea);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] +=
            std::max(0.0, updatedFlexuralMassPerArea - priorFlexuralMassPerArea);
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(columns, ejectaSoluteExchange.combined());

    if (workspace.accretionCells.empty() || !(accretionWeightSum > 0.0)) {
        depositAccretedProjectileMassOnCell(columns, hostCell, projectileMaterial, solidAccretedMassKilograms,
                                            solidIncomingEnthalpyJoules);
        return;
    }
    double remainingMass = solidAccretedMassKilograms;
    double remainingEnthalpy = solidIncomingEnthalpyJoules;
    const std::size_t lastIndex = workspace.accretionCells.size() - 1U;
    for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
        const std::uint32_t cellIndex = workspace.accretionCells[slot];
        const double share = workspace.accretionWeights[slot] / accretionWeightSum;
        const double massShare =
            (slot == lastIndex) ? remainingMass : std::min(remainingMass, solidAccretedMassKilograms * share);
        const double enthalpyShare =
            (slot == lastIndex) ? remainingEnthalpy : std::min(remainingEnthalpy, solidIncomingEnthalpyJoules * share);
        remainingMass -= massShare;
        remainingEnthalpy -= enthalpyShare;
        depositAccretedProjectileMassOnCell(columns, cellIndex, projectileMaterial, massShare, enthalpyShare);
    }
}

} // namespace derivean::simulation::columnImpacts::detail
