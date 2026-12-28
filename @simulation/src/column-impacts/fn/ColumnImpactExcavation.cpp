// Cohesive resolved impact basin excavation, ejecta deposition, and 4-component crustal load transfer (292 lines).
#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

bool excavateResolvedColumnImpactBasin(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, const crustalImpacts::BolideImpactSurfaceResponse& response,
    const ProjectileMaterialComposition& projectileMaterial, double solidAccretedMassKilograms,
    double solidIncomingEnthalpyJoules, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, double& meltWeightSumOut, double& accretionWeightSumOut) {
    const BasinQuadratureSummary quadrature = detail::sampleResolvedBasinFootprintQuadrature(
        columns, hostCell, freshCrater, surfaceGravityMetersPerSecondSquared, characteristicCellSpacingMeters,
        workspace);
    if (!(quadrature.negativeVolumeCubicMeters > 0.0 && quadrature.positiveVolumeCubicMeters > 0.0)) {
        return false;
    }

    const double penetrationKeelFactor = std::clamp((response.lithosphericPenetrationRatio - 0.5) / 1.0, 0.0, 1.0) *
                                         maximumBasinCratonicKeelDisruptionFraction;
    world::CompensatedSum excavatedFelsicSum{};
    world::CompensatedSum excavatedBasaltSum{};
    world::CompensatedSum excavatedIronSum{};
    world::CompensatedSum excavatedEnergySum{};
    world::CompensatedSum excavatedCoarseSum{};
    world::CompensatedSum excavatedFineSum{};
    world::CompensatedSum excavatedCarbonateSum{};
    world::CompensatedSum excavatedEvaporiteSum{};
    double positiveDepositWeightSum = 0.0;
    std::size_t lastPositiveIndex = workspace.quadratureCells.size();

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (deltaMeters > 0.0) {
            positiveDepositWeightSum += deltaMeters * workspace.quadratureCellAreasSquareMeters[entry];
            lastPositiveIndex = entry;
        }
    }
    if (!(positiveDepositWeightSum > 0.0) || lastPositiveIndex >= workspace.quadratureCells.size()) {
        return false;
    }

    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double felsicAiryBuoyancyFactor = (mantleDensity - felsicDensity) / mantleDensity;
    constexpr double basaltAiryBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (!(deltaMeters < 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = workspace.quadratureCells[entry];
        const double area = workspace.quadratureCellAreasSquareMeters[entry];
        const double availableFelsic = columns.felsicMassKilograms[cellIndex];
        const double availableBasalt = columns.basaltMassKilograms[cellIndex];
        const double availableIron = columns.surfaceIronMassKilograms[cellIndex];
        const double totalCrustMass = availableFelsic + availableBasalt + availableIron;
        if (!(totalCrustMass > 0.0)) {
            continue;
        }
        const double felsicThickness = availableFelsic / (felsicDensity * area);
        const double basaltThickness = availableBasalt / (basaltDensity * area);
        const double ironThickness = availableIron / (ironDensity * area);
        const double maximumExcavatedThicknessMeters =
            maximumColumnExcavationCrustFraction * (felsicThickness + basaltThickness + ironThickness);
        if (!(maximumExcavatedThicknessMeters > 0.0)) {
            continue;
        }

        // Convert final post-collapse crater basin depth (-deltaMeters) to Airy-compensated crustal thickness removal
        // Delta H = Delta z / (1 - rho_c / rho_m) top-down across buoyant silicate layers so post-rebound basin relief
        // matches physical crater depth instead of rebounding by ~5.5x-9.4x (Melosh 1989; Wieczorek & Phillips 1999).
        double remainingElevationDropMeters = -deltaMeters;
        double remainingThicknessBudgetMeters = maximumExcavatedThicknessMeters;
        const double felsicDepth = std::min(
            {remainingElevationDropMeters / felsicAiryBuoyancyFactor, felsicThickness, remainingThicknessBudgetMeters});
        remainingElevationDropMeters =
            std::max(0.0, remainingElevationDropMeters - felsicDepth * felsicAiryBuoyancyFactor);
        remainingThicknessBudgetMeters = std::max(0.0, remainingThicknessBudgetMeters - felsicDepth);
        const double basaltDepth = std::min(
            {remainingElevationDropMeters / basaltAiryBuoyancyFactor, basaltThickness, remainingThicknessBudgetMeters});
        remainingElevationDropMeters =
            std::max(0.0, remainingElevationDropMeters - basaltDepth * basaltAiryBuoyancyFactor);
        remainingThicknessBudgetMeters = std::max(0.0, remainingThicknessBudgetMeters - basaltDepth);
        const double ironDepth =
            std::min({remainingElevationDropMeters, ironThickness, remainingThicknessBudgetMeters});
        const double felsicRemoved = std::min(availableFelsic, felsicDepth * area * felsicDensity);
        const double basaltRemoved = std::min(availableBasalt, basaltDepth * area * basaltDensity);
        const double ironRemoved = std::min(availableIron, ironDepth * area * ironDensity);
        const double removedMass = felsicRemoved + basaltRemoved + ironRemoved;
        if (!(removedMass > 0.0)) {
            continue;
        }
        const double removedFraction = std::clamp(removedMass / totalCrustMass, 0.0, 1.0);
        const double removedEnergy = std::min(columns.crustInternalEnergyJoules[cellIndex],
                                              columns.crustInternalEnergyJoules[cellIndex] * removedFraction);
        const double availableSilicate = availableFelsic + availableBasalt;
        const double removedSilicate = felsicRemoved + basaltRemoved;
        const double silicateRemovedFraction =
            availableSilicate > 0.0 ? std::clamp(removedSilicate / availableSilicate, 0.0, 1.0) : 0.0;
        const auto detachment = planetColumns::evaluateTopDownSiliciclasticDetachment(
            availableBasalt, availableFelsic, columns.coarseSiliciclasticMassKilograms[cellIndex],
            columns.fineSiliciclasticMassKilograms[cellIndex], removedSilicate, 0.65, 0.0);
        const double removedCarbonate =
            std::min(columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex],
                     columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] * silicateRemovedFraction);

        const double priorFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex, 1.0 / area);
        const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
        const double removedEvaporitePerArea = std::max(0.0, columns.evaporiteThicknessMeters[cellIndex]) *
                                               removedFraction *
                                               columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
        const double inverseArea = 1.0 / area;
        const double liberatedFluidPerArea =
            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                columns.stratigraphy, cellIndex, basaltRemoved * inverseArea, felsicRemoved * inverseArea,
                detachment.donorRemovedCoarseKilograms * inverseArea,
                detachment.donorRemovedFineKilograms * inverseArea, removedCarbonate * inverseArea,
                removedEvaporitePerArea, ironRemoved * inverseArea, true);
        if (liberatedFluidPerArea > 0.0) {
            const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                columns, cellIndex, liberatedFluidPerArea * area);
            if (runoff > 0.0) {
                columns.atmosphere.condensedSurfaceWaterMassKilograms += runoff;
            }
        }
        columns.crustInternalEnergyJoules[cellIndex] -= removedEnergy;
        columns.soilRegolithMassKilograms[cellIndex] = 0.0;
        static_cast<void>(detail::oxidizeOrBuryColumnDestroyedVegetationCarbon(columns, cellIndex, true));
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
        planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, previousCarbonate);
        const double updatedFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex,
                                                                                        inverseArea);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
            std::max(0.0, columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] -
                              std::max(0.0, priorFlexuralMassPerArea - updatedFlexuralMassPerArea));
        const double surfaceRetention = std::clamp(1.0 - removedFraction, 0.0, 1.0);
        columns.maficVolcanicEdificeThicknessMeters[cellIndex] *= surfaceRetention;
        columns.felsicVolcanicEdificeThicknessMeters[cellIndex] *= surfaceRetention;
        columns.glacialErosionDepthMeters[cellIndex] *= surfaceRetention;
        if (penetrationKeelFactor > 0.0 && columns.cratonicKeelThicknessMeters[cellIndex] > 0.0) {
            columns.cratonicKeelThicknessMeters[cellIndex] *=
                std::max(0.0, 1.0 - penetrationKeelFactor * removedFraction);
        }

        world::accumulate(excavatedFelsicSum, felsicRemoved);
        world::accumulate(excavatedBasaltSum, basaltRemoved);
        world::accumulate(excavatedIronSum, ironRemoved);
        world::accumulate(excavatedEnergySum, removedEnergy);
        world::accumulate(excavatedCoarseSum, detachment.transportedCoarseKilograms);
        world::accumulate(excavatedFineSum, detachment.transportedFineKilograms);
        world::accumulate(excavatedCarbonateSum, removedCarbonate);
        world::accumulate(excavatedEvaporiteSum, removedEvaporitePerArea * area);
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }

    const double totalExcavatedFelsic = world::combined(excavatedFelsicSum);
    const double totalExcavatedBasalt = world::combined(excavatedBasaltSum);
    const double totalExcavatedIron = world::combined(excavatedIronSum);
    const double totalExcavatedEnergy = world::combined(excavatedEnergySum);
    const double totalExcavatedCoarse = world::combined(excavatedCoarseSum);
    const double totalExcavatedFine = world::combined(excavatedFineSum);
    const double totalExcavatedCarbonate = world::combined(excavatedCarbonateSum);
    const double totalExcavatedEvaporite = world::combined(excavatedEvaporiteSum);
    const double totalExcavatedMass = totalExcavatedFelsic + totalExcavatedBasalt + totalExcavatedIron;
    if (!(totalExcavatedMass > 0.0)) {
        return false;
    }
    summaryInOut.excavatedCrustMassKilograms += totalExcavatedMass;

    double remainingFelsic = totalExcavatedFelsic;
    double remainingBasalt = totalExcavatedBasalt;
    double remainingIron = totalExcavatedIron;
    double remainingEnergy = totalExcavatedEnergy;
    double remainingCoarse = totalExcavatedCoarse;
    double remainingFine = totalExcavatedFine;
    double remainingCarbonate = totalExcavatedCarbonate;
    double remainingEvaporite = totalExcavatedEvaporite;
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
        const double addFelsic = isLast ? remainingFelsic : std::min(remainingFelsic, totalExcavatedFelsic * share);
        const double addBasalt = isLast ? remainingBasalt : std::min(remainingBasalt, totalExcavatedBasalt * share);
        const double addIron = isLast ? remainingIron : std::min(remainingIron, totalExcavatedIron * share);
        const double addEnergy = isLast ? remainingEnergy : std::min(remainingEnergy, totalExcavatedEnergy * share);
        const double addCoarse = isLast ? remainingCoarse : std::min(remainingCoarse, totalExcavatedCoarse * share);
        const double addFine = isLast ? remainingFine : std::min(remainingFine, totalExcavatedFine * share);
        const double addCarbonate =
            isLast ? remainingCarbonate : std::min(remainingCarbonate, totalExcavatedCarbonate * share);
        const double addEvaporite =
            isLast ? remainingEvaporite : std::min(remainingEvaporite, totalExcavatedEvaporite * share);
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
        request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = unfrozenWaterMass * inverseReceiverArea;
        const double withdrawnWaterPerArea =
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
        if (withdrawnWaterPerArea > 0.0) {
            planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(columns, cellIndex,
                                                                         withdrawnWaterPerArea * receiverArea);
        }
        columns.crustInternalEnergyJoules[cellIndex] += addEnergy;
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
        const double updatedFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex,
                                                                                        inverseReceiverArea);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] +=
            std::max(0.0, updatedFlexuralMassPerArea - priorFlexuralMassPerArea);
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }

    // Distribute accreted solid projectile mass + incoming enthalpy conservatively across proximal basin footprint.
    if (workspace.accretionCells.empty() || !(quadrature.accretionWeightSum > 0.0)) {
        depositAccretedProjectileMassOnCell(columns, hostCell, projectileMaterial, solidAccretedMassKilograms,
                                            solidIncomingEnthalpyJoules);
    } else {
        double remainingMass = solidAccretedMassKilograms;
        double remainingEnthalpy = solidIncomingEnthalpyJoules;
        const std::size_t lastIndex = workspace.accretionCells.size() - 1U;
        for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
            const std::uint32_t cellIndex = workspace.accretionCells[slot];
            const double share = workspace.accretionWeights[slot] / quadrature.accretionWeightSum;
            const double massShare =
                (slot == lastIndex) ? remainingMass : std::min(remainingMass, solidAccretedMassKilograms * share);
            const double enthalpyShare = (slot == lastIndex)
                                             ? remainingEnthalpy
                                             : std::min(remainingEnthalpy, solidIncomingEnthalpyJoules * share);
            remainingMass -= massShare;
            remainingEnthalpy -= enthalpyShare;
            depositAccretedProjectileMassOnCell(columns, cellIndex, projectileMaterial, massShare, enthalpyShare);
        }
    }

    meltWeightSumOut = quadrature.meltWeightSum;
    accretionWeightSumOut = quadrature.accretionWeightSum;
    return true;
}

} // namespace derivean::simulation::columnImpacts
