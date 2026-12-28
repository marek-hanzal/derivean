#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

[[nodiscard]] StratigraphicHorizonUnit buildIncomingHorizonUnit(const StratigraphicDepositionRequest& request,
                                                                double& withdrawnSurfaceWaterPerAreaOut) noexcept {
    withdrawnSurfaceWaterPerAreaOut = 0.0;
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
            withdrawnSurfaceWaterPerAreaOut = drawnWater;
            const auto lithology = properties.dominantLithology;
            if (lithology == HorizonDominantLithology::Carbonate) {
                incoming.dissolvedCarbonateSoluteFraction = static_cast<float>(freshSubaqueousCarbonateSoluteFraction);
            } else if (lithology == HorizonDominantLithology::Evaporite) {
                incoming.dissolvedHaliteSaltsSoluteFraction = static_cast<float>(freshSubaqueousHaliteSoluteFraction);
            } else if (lithology == HorizonDominantLithology::CoarseClastic ||
                       lithology == HorizonDominantLithology::FineClastic) {
                incoming.dissolvedSilicaAndIronSoluteFraction =
                    static_cast<float>(freshSubaqueousSilicaIronSoluteFraction);
            }
        }
    }
    return incoming;
}

} // namespace

double depositOntoColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                     const StratigraphicDepositionRequest& request) noexcept {
    if (columnIndex >= state.activeUnitCount.size() || state.layers.empty()) {
        return 0.0;
    }
    double withdrawnSurfaceWaterPerArea = 0.0;
    StratigraphicHorizonUnit incoming = buildIncomingHorizonUnit(request, withdrawnSurfaceWaterPerArea);
    const auto incomingProperties = evaluateHorizonMassAndThickness(incoming);
    if (!(incomingProperties.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        return 0.0;
    }

    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    if (activeCount == 0U) {
        incoming.basalUnconformitySharpness = request.forceUnconformityBoundary ? 1.0F : 0.0F;
        writeStratigraphicHorizonUnit(state, columnIndex, 0U, incoming);
        state.activeUnitCount[columnIndex] = 1U;
        state.erosionHiatusPending[columnIndex] = 0U;
        return withdrawnSurfaceWaterPerArea;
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
        return withdrawnSurfaceWaterPerArea;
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
    return withdrawnSurfaceWaterPerArea;
}

} // namespace derivean::simulation::columnStratigraphy
