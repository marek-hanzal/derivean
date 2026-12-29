#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalDetachedTalusDeposit.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

inline void absorbDepositIntoExistingSpan(
    StratifiedColumnSpan& targetSpan, const DetachedTalusDeposit& deposit, double ceilingCapElevationMeters,
    bool allowVerticalGrowth, const StratifiedContinuumMaterialCatalog& catalog, double& drainedSolidPerAreaInOut,
    double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
    const double existingSolidMass = targetSpan.solidMassKilogramsPerSquareMeter;
    const double existingSolidVolume =
        existingSolidMass /
        std::max(static_cast<double>(targetSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    const double maximumTopMeters = allowVerticalGrowth
                                        ? (std::isfinite(ceilingCapElevationMeters)
                                               ? std::max(targetSpan.topElevationMeters, ceilingCapElevationMeters)
                                               : std::numeric_limits<double>::infinity())
                                        : targetSpan.topElevationMeters;

    double acceptedFraction = 1.0;
    if (std::isfinite(maximumTopMeters) && deposit.solidVolumeDepthMeters > 0.0) {
        const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(targetSpan, catalog);
        const double minimumPorosity = std::max(solidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
        const double maximumThicknessMeters =
            std::max(maximumTopMeters - targetSpan.bottomElevationMeters, minimumSpanThicknessMeters);
        const double maximumSolidVolume = maximumThicknessMeters * (1.0 - minimumPorosity);
        const double availableSolidVolumeRoom = std::max(0.0, maximumSolidVolume - existingSolidVolume);
        acceptedFraction = std::clamp(availableSolidVolumeRoom / deposit.solidVolumeDepthMeters, 0.0, 1.0);
    }

    drainDepositFraction(deposit, 1.0 - acceptedFraction, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                         drainedSolutePerAreaInOut);
    if (acceptedFraction <= 0.0) {
        return;
    }

    const double acceptedSolidMass = deposit.solidMassPerAreaKilogramsPerSquareMeter * acceptedFraction;
    const double acceptedSolidVolume = deposit.solidVolumeDepthMeters * acceptedFraction;
    const double combinedSolidVolume = existingSolidVolume + acceptedSolidVolume;
    ConstituentMassFractionArray combinedConstituentMasses{};
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        combinedConstituentMasses[constituentIndex] =
            existingSolidMass * targetSpan.constituentSolidMassFractions[constituentIndex] +
            deposit.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] * acceptedFraction;
    }
    std::uint32_t dominantRowIndex = targetSpan.materialPropertyRowIndex;
    targetSpan.constituentSolidMassFractions = normalizeConstituentMassFractions(
        combinedConstituentMasses, targetSpan.materialPropertyRowIndex, dominantRowIndex);
    targetSpan.materialPropertyRowIndex = dominantRowIndex;
    targetSpan.solidMassKilogramsPerSquareMeter += acceptedSolidMass;
    if (combinedSolidVolume > 1.0e-12) {
        targetSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
            static_cast<float>(targetSpan.solidMassKilogramsPerSquareMeter / combinedSolidVolume);
    }
    if (targetSpan.solidMassKilogramsPerSquareMeter > 0.0) {
        targetSpan.temperatureKelvin =
            static_cast<float>((existingSolidMass * static_cast<double>(targetSpan.temperatureKelvin) +
                                deposit.weightedTemperatureSum * acceptedFraction) /
                               targetSpan.solidMassKilogramsPerSquareMeter);
    }
    if (allowVerticalGrowth) {
        const double idealThicknessMeters =
            std::max(combinedSolidVolume / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);
        targetSpan.topElevationMeters = std::clamp(targetSpan.bottomElevationMeters + idealThicknessMeters,
                                                   targetSpan.topElevationMeters, maximumTopMeters);
    }
    std::array<double, maximumReactiveSoluteSpeciesCount> acceptedSolutes{};
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        acceptedSolutes[speciesIndex] =
            deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] * acceptedFraction;
    }
    mergeIncomingPoreFluidIntoSpan(targetSpan, deposit.carrierFluidPropertyRowIndex,
                                   deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter * acceptedFraction,
                                   acceptedSolutes, catalog, drainedFluidPerAreaInOut, drainedSolutePerAreaInOut);
    const double updatedThickness =
        std::max(targetSpan.topElevationMeters - targetSpan.bottomElevationMeters, minimumSpanThicknessMeters);
    synchronizeSpanDerivedState(targetSpan, catalog);
    expelExcessFluidFromReducedPoreSpace(targetSpan, catalog, updatedThickness, drainedFluidPerAreaInOut,
                                         drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(targetSpan, catalog);
}

// Inserts detached talus strictly onto the floor at insertionIndex, merging into an existing unconsolidated floor
// talus span when present and remaining strictly below ceilingCapElevationMeters.
template <typename ColumnSpanBuffer>
inline void depositTalusAtInsertionIndex(
    DetachedTalusDeposit& deposit, ColumnSpanBuffer& columnSpans, std::size_t insertionIndex,
    double basalElevationMeters, double ceilingCapElevationMeters, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut, double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) {
    if (!deposit.hasAnyMass()) {
        return;
    }
    const std::size_t boundedIndex = std::min(insertionIndex, columnSpans.size());
    if (deposit.solidMassPerAreaKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
        drainDepositFraction(deposit, 1.0, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                             drainedSolutePerAreaInOut);
        deposit = DetachedTalusDeposit{};
        return;
    }

    if (boundedIndex > 0U && isUnconsolidatedTalusSpan(columnSpans[boundedIndex - 1U])) {
        absorbDepositIntoExistingSpan(columnSpans[boundedIndex - 1U], deposit, ceilingCapElevationMeters, true, catalog,
                                      drainedSolidPerAreaInOut, drainedFluidPerAreaInOut, drainedSolutePerAreaInOut);
        deposit = DetachedTalusDeposit{};
        return;
    }

    const double floorElevationMeters =
        (boundedIndex == 0U) ? basalElevationMeters : columnSpans[boundedIndex - 1U].topElevationMeters;
    const double availableGapHeightMeters = std::isfinite(ceilingCapElevationMeters)
                                                ? std::max(0.0, ceilingCapElevationMeters - floorElevationMeters)
                                                : std::numeric_limits<double>::infinity();
    const double idealTalusThicknessMeters =
        std::max(deposit.solidVolumeDepthMeters / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);

    if (availableGapHeightMeters <= minimumSpanThicknessMeters) {
        if (boundedIndex > 0U) {
            absorbDepositIntoExistingSpan(columnSpans[boundedIndex - 1U], deposit, ceilingCapElevationMeters, false,
                                          catalog, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                                          drainedSolutePerAreaInOut);
        } else {
            drainDepositFraction(deposit, 1.0, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                                 drainedSolutePerAreaInOut);
        }
        deposit = DetachedTalusDeposit{};
        return;
    }

    std::uint32_t depositDominantRowIndex = deposit.materialPropertyRowIndex;
    const ConstituentMassFractionArray depositFractions =
        normalizeConstituentMassFractions(deposit.constituentSolidMassPerAreaKilogramsPerSquareMeter,
                                          deposit.materialPropertyRowIndex, depositDominantRowIndex);
    const SolidMatrixPropertyRow depositSolidRow =
        evaluateEffectiveSolidMatrixRowForFractions(depositFractions, depositDominantRowIndex, catalog);
    const double placedThicknessMeters = std::min(idealTalusThicknessMeters, availableGapHeightMeters);
    const double minimumPorosity = std::max(depositSolidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
    const double maximumSolidVolume = placedThicknessMeters * (1.0 - minimumPorosity);
    const double acceptedFraction = deposit.solidVolumeDepthMeters > 0.0
                                        ? std::clamp(maximumSolidVolume / deposit.solidVolumeDepthMeters, 0.0, 1.0)
                                        : 1.0;
    const double acceptedSolidMass = deposit.solidMassPerAreaKilogramsPerSquareMeter * acceptedFraction;
    if (acceptedSolidMass <= minimumSolidMassKilogramsPerSquareMeter) {
        drainDepositFraction(deposit, 1.0, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                             drainedSolutePerAreaInOut);
        deposit = DetachedTalusDeposit{};
        return;
    }
    drainDepositFraction(deposit, 1.0 - acceptedFraction, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
                         drainedSolutePerAreaInOut);

    StratifiedColumnSpan talusSpan{};
    talusSpan.bottomElevationMeters = floorElevationMeters;
    talusSpan.topElevationMeters = floorElevationMeters + placedThicknessMeters;
    talusSpan.constituentSolidMassFractions = depositFractions;
    talusSpan.materialPropertyRowIndex = depositDominantRowIndex;
    talusSpan.carrierFluidPropertyRowIndex = deposit.carrierFluidPropertyRowIndex;
    talusSpan.solidMassKilogramsPerSquareMeter = acceptedSolidMass;
    talusSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        static_cast<float>(deposit.solidVolumeDepthMeters > 1.0e-12
                               ? (deposit.solidMassPerAreaKilogramsPerSquareMeter / deposit.solidVolumeDepthMeters)
                               : depositSolidRow.solidGrainDensityKilogramsPerCubicMeter);
    talusSpan.cementationFraction = 0.0f;
    talusSpan.brittleDamageFraction = 1.0f;
    talusSpan.temperatureKelvin =
        static_cast<float>(deposit.weightedTemperatureSum / deposit.solidMassPerAreaKilogramsPerSquareMeter);
    talusSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
        deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter * acceptedFraction;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        talusSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
            deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] * acceptedFraction;
    }

    synchronizeSpanDerivedState(talusSpan, catalog);
    expelExcessFluidFromReducedPoreSpace(talusSpan, catalog, placedThicknessMeters, drainedFluidPerAreaInOut,
                                         drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(talusSpan, catalog);

    columnSpans.insert(columnSpans.begin() + static_cast<std::ptrdiff_t>(boundedIndex), talusSpan);
    deposit = DetachedTalusDeposit{};
}

} // namespace derivean::engine::stratifiedContinuum::detail
