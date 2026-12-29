#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

// Draws dissolved solutes from ambient surface reservoirs strictly in proportion to withdrawn subaqueous pore water,
// capped uniformly by the data-driven geochemical saturation bounds in aqueousPoreSoluteTable (Plummer & Busenberg
// 1982; Rimstidt & Barnes 1980; Pitzer, Peiper & Busey 1984; docs/credits.md) with zero hardcoded lithology branches.
void drawAmbientSubaqueousPoreSolutes(const StratigraphicDepositionRequest& request, double drawnWaterPerArea,
                                      StratigraphicHorizonUnit& incoming,
                                      StratigraphicDepositionOutput& output) noexcept {
    const double availableWater = std::max(0.0, request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter);
    if (!(drawnWaterPerArea > 0.0) || !(availableWater > 0.0)) {
        return;
    }
    const double drawFraction = std::clamp(drawnWaterPerArea / availableWater, 0.0, 1.0);
    const std::array<double, aqueousPoreSoluteSpeciesCount> availableSolutes{
        std::max(0.0, request.availableSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter),
        std::max(0.0, request.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter),
        std::max(0.0, request.availableSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter),
    };
    const std::array<double, aqueousPoreSoluteSpeciesCount> existingSolutes{
        incoming.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
        incoming.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
        incoming.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
    };

    const double totalWaterAfterDraw = incoming.poreFluidMassPerAreaKilogramsPerSquareMeter;
    if (!(totalWaterAfterDraw >= minimumNormalPoreFluidMassPerAreaKilogramsPerSquareMeter)) {
        return;
    }
    std::array<double, aqueousPoreSoluteSpeciesCount> drawnSolutes{0.0, 0.0, 0.0};
    double proposedAddedTotal = 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < aqueousPoreSoluteSpeciesCount; ++speciesIndex) {
        const double maximumFraction = aqueousPoreSoluteTable[speciesIndex].maximumPhysicalSolutionMassFraction;
        const double maximumSoluteMass =
            totalWaterAfterDraw * (maximumFraction / std::max(1.0 - maximumFraction, 1.0e-6));
        const double remainingSpeciesCapacity = std::max(0.0, maximumSoluteMass - existingSolutes[speciesIndex]);
        const double ambientOffer = availableSolutes[speciesIndex] * drawFraction;
        drawnSolutes[speciesIndex] = std::min(ambientOffer, remainingSpeciesCapacity);
        proposedAddedTotal += drawnSolutes[speciesIndex];
    }

    const double existingTotalSolutes = existingSolutes[0U] + existingSolutes[1U] + existingSolutes[2U];
    const double maximumCombinedSolutes =
        totalWaterAfterDraw * (maximumTotalPoreSoluteSolutionMassFraction /
                               std::max(1.0 - maximumTotalPoreSoluteSolutionMassFraction, 1.0e-6));
    const double remainingCombinedCapacity = std::max(0.0, maximumCombinedSolutes - existingTotalSolutes);
    if (proposedAddedTotal > remainingCombinedCapacity && proposedAddedTotal > 0.0) {
        const double scale = remainingCombinedCapacity / proposedAddedTotal;
        for (double& speciesDraw : drawnSolutes) {
            speciesDraw *= scale;
        }
    }

    incoming.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter += drawnSolutes[carbonateAqueousSoluteIndex];
    incoming.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
        drawnSolutes[silicaAndIronAqueousSoluteIndex];
    incoming.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
        drawnSolutes[haliteSaltsAqueousSoluteIndex];
    output.withdrawnSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter = drawnSolutes[carbonateAqueousSoluteIndex];
    output.withdrawnSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
        drawnSolutes[silicaAndIronAqueousSoluteIndex];
    output.withdrawnSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter =
        drawnSolutes[haliteSaltsAqueousSoluteIndex];
}

[[nodiscard]] StratigraphicHorizonUnit buildIncomingHorizonUnit(const StratigraphicDepositionRequest& request,
                                                                StratigraphicDepositionOutput& outputOut) noexcept {
    outputOut = StratigraphicDepositionOutput{};
    StratigraphicHorizonUnit incoming{};
    incoming.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.maficSilicateMassPerAreaKilogramsPerSquareMeter);
    incoming.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
    incoming.coarseClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.coarseClasticMassPerAreaKilogramsPerSquareMeter);
    incoming.fineClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.fineClasticMassPerAreaKilogramsPerSquareMeter);
    incoming.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
    incoming.evaporiteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.evaporiteMassPerAreaKilogramsPerSquareMeter);
    incoming.surfaceIronMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.surfaceIronMassPerAreaKilogramsPerSquareMeter);
    incoming.poreFluidMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter);
    incoming.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.incomingCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
    incoming.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.incomingSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
    incoming.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, request.incomingHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    incoming.porosityFraction = std::clamp(request.initialPorosityFraction, 0.0F, maximumStratigraphicPorosityFraction);
    incoming.cementationFraction = std::clamp(request.initialCementationFraction, 0.0F, 1.0F);
    incoming.depositionLocalizationFraction = std::clamp(request.depositionLocalizationFraction, 0.0F, 1.0F);
    incoming.transportSourceAzimuthRadians = request.transportSourceAzimuthRadians;
    incoming.depositionTimeGigayears = std::max(0.0F, request.depositionTimeGigayears);
    incoming.causalHistoryEventIdentifier = request.causalHistoryEventIdentifier;
    clampStratigraphicHorizonUnitInPlace(incoming);

    if (request.subaqueousDeposition && request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter > 0.0 &&
        incoming.porosityFraction > 0.0F) {
        const auto properties = evaluateHorizonPhysicalProperties(incoming);
        const double remainingPoreCapacity = std::max(0.0, properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter -
                                                               incoming.poreFluidMassPerAreaKilogramsPerSquareMeter);
        if (remainingPoreCapacity > 0.0) {
            const double drawnWater =
                std::min(request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter, remainingPoreCapacity);
            incoming.poreFluidMassPerAreaKilogramsPerSquareMeter += drawnWater;
            outputOut.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter = drawnWater;
            drawAmbientSubaqueousPoreSolutes(request, drawnWater, incoming, outputOut);
        }
    }
    syncStratigraphicUnitSoluteFractionsFromMasses(incoming);
    return incoming;
}

} // namespace

StratigraphicDepositionOutput depositOntoColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                            const StratigraphicDepositionRequest& request) noexcept {
    StratigraphicDepositionOutput output{};
    if (columnIndex >= state.activeUnitCount.size() || state.layers.empty()) {
        return output;
    }
    StratigraphicHorizonUnit incoming = buildIncomingHorizonUnit(request, output);
    const auto incomingProperties = evaluateHorizonMassAndThickness(incoming);
    if (!(incomingProperties.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return StratigraphicDepositionOutput{};
    }

    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    if (activeCount == 0U) {
        incoming.basalUnconformitySharpness = request.forceUnconformityBoundary ? 1.0F : 0.0F;
        writeStratigraphicHorizonUnit(state, columnIndex, 0U, incoming);
        state.activeUnitCount[columnIndex] = 1U;
        state.erosionHiatusPending[columnIndex] = 0U;
        return output;
    }

    const std::uint32_t topIndex = static_cast<std::uint32_t>(activeCount - 1U);
    const StratigraphicHorizonUnit topUnit = readStratigraphicHorizonUnit(state, columnIndex, topIndex);
    const auto topProperties = evaluateHorizonMassAndThickness(topUnit);
    const bool hasErosionHiatus = (state.erosionHiatusPending[columnIndex] != 0U) || request.forceUnconformityBoundary;
    const bool topIsCrystallineBasement = isCrystallineDominatedUnit(topUnit);
    const bool incomingIsSurficialSediment = !isCrystallineDominatedUnit(incoming);
    const bool sedimentOverCrystallineBasement = topIsCrystallineBasement && incomingIsSurficialSediment;
    const bool regimeChanged = (topProperties.dominantLithology != incomingProperties.dominantLithology) ||
                               (request.isExtrusiveCrystallineEmplacement && !topIsCrystallineBasement);
    const bool angularUnconformity =
        regimeChanged &&
        (topUnit.brittleDamageFraction >= angularUnconformityDamageThreshold ||
         std::abs(static_cast<double>(incoming.depositionTimeGigayears) -
                  static_cast<double>(topUnit.depositionTimeGigayears)) >= unconformityAgeGapThresholdGigayears);
    const bool substantialDeposit =
        sedimentOverCrystallineBasement ||
        incomingProperties.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters ||
        (request.forceUnconformityBoundary && incomingProperties.bulkThicknessMeters >= 1.0);
    const bool shouldOpenNewUnit = sedimentOverCrystallineBasement ||
                                   ((hasErosionHiatus || regimeChanged) && substantialDeposit &&
                                    topProperties.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters);

    if (!shouldOpenNewUnit) {
        StratigraphicHorizonUnit combined = mergeStratigraphicHorizonUnits(topUnit, incoming, false);
        writeStratigraphicHorizonUnit(state, columnIndex, topIndex, combined);
        if (incomingProperties.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters) {
            state.erosionHiatusPending[columnIndex] = 0U;
        }
        return output;
    }

    incoming.basalUnconformitySharpness =
        hasErosionHiatus ? 1.0F
                         : (angularUnconformity ? std::clamp(topUnit.brittleDamageFraction * 2.0F, 0.35F, 1.0F) : 0.0F);
    if (activeCount >= state.layers.size()) {
        mergeDeepestCompatibleHorizonPair(state, columnIndex);
    }
    const std::uint8_t updatedActiveCount = state.activeUnitCount[columnIndex];
    if (updatedActiveCount < state.layers.size()) {
        writeStratigraphicHorizonUnit(state, columnIndex, static_cast<std::uint32_t>(updatedActiveCount), incoming);
        state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(updatedActiveCount + 1U);
    } else {
        const std::uint32_t fallbackTopIndex = static_cast<std::uint32_t>(updatedActiveCount - 1U);
        writeStratigraphicHorizonUnit(
            state, columnIndex, fallbackTopIndex,
            mergeStratigraphicHorizonUnits(readStratigraphicHorizonUnit(state, columnIndex, fallbackTopIndex), incoming,
                                           false));
    }
    state.erosionHiatusPending[columnIndex] = 0U;
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
