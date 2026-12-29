#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"

#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

void drainIncompatibleTraceFluidBeforeInfiltration(
    StratifiedColumnSpan& targetSpan, std::uint32_t incomingFluidRowIndex,
    const StratifiedContinuumMaterialCatalog& catalog,
    std::array<double, maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) noexcept {
    const std::uint32_t existingRowIndex = clampCarrierFluidRowIndex(targetSpan.carrierFluidPropertyRowIndex);
    const std::uint32_t targetRowIndex = clampCarrierFluidRowIndex(incomingFluidRowIndex);
    if (existingRowIndex == targetRowIndex) {
        return;
    }
    const auto& existingFluidRow = resolveCarrierFluidRow(catalog, existingRowIndex);
    const double existingDepthMeters = std::max(0.0, targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                       std::max(existingFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    if (existingDepthMeters > minimumFluidVolumeDepthMeters) {
        return;
    }
    (void)drainSpanSubThresholdTraceFluid(targetSpan, catalog, drainedFluidByRowPerAreaInOut,
                                          drainedSolutesPerAreaInOut);
    targetSpan.carrierFluidPropertyRowIndex = targetRowIndex;
}

void depositMultiFluidTalusAtInsertionIndex(
    MultiFluidDetachedDeposit& deposit, StratifiedColumnSpanBucket& columnSpans, std::size_t insertionIndex,
    double basalElevationMeters, double ceilingCapElevationMeters, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut, std::array<double, maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) {
    if (!deposit.hasAnyMass()) {
        return;
    }
    const std::size_t boundedIndex = std::min(insertionIndex, columnSpans.size());
    if (deposit.solidMassPerAreaKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
        drainedSolidPerAreaInOut += deposit.solidMassPerAreaKilogramsPerSquareMeter;
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            drainedFluidByRowPerAreaInOut[rowIndex] += deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex];
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                drainedSolutesPerAreaInOut[speciesIndex] +=
                    deposit.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex];
            }
        }
        deposit = MultiFluidDetachedDeposit{};
        return;
    }

    std::uint32_t dominantIncomingRow = 0U;
    double largestIncomingFluid = -1.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        if (deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] > largestIncomingFluid) {
            largestIncomingFluid = deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex];
            dominantIncomingRow = rowIndex;
        }
    }

    const double floorMeters =
        (boundedIndex == 0U) ? basalElevationMeters : columnSpans[boundedIndex - 1U].topElevationMeters;
    const double availableGapMeters = std::isfinite(ceilingCapElevationMeters)
                                          ? std::max(0.0, ceilingCapElevationMeters - floorMeters)
                                          : std::numeric_limits<double>::infinity();
    const double idealTalusThicknessMeters =
        std::max(deposit.solidVolumeDepthMeters / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);
    const double placedThicknessMeters = std::min(idealTalusThicknessMeters, availableGapMeters);
    const bool mergesIntoPreviousSpan =
        boundedIndex > 0U &&
        (stratifiedContinuum::detail::isUnconsolidatedTalusSpan(columnSpans[boundedIndex - 1U]) ||
         availableGapMeters <= minimumSpanThicknessMeters || placedThicknessMeters < sliverMergeThicknessMeters ||
         (columnSpans[boundedIndex - 1U].topElevationMeters - columnSpans[boundedIndex - 1U].bottomElevationMeters) <
             sliverMergeThicknessMeters);

    std::uint32_t chosenFluidRow = dominantIncomingRow;
    if (mergesIntoPreviousSpan) {
        auto& existingSpan = columnSpans[boundedIndex - 1U];
        const std::uint32_t existingRowIndex = clampCarrierFluidRowIndex(existingSpan.carrierFluidPropertyRowIndex);
        const auto& existingRow = resolveCarrierFluidRow(catalog, existingRowIndex);
        const double existingDepth = std::max(0.0, existingSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                     std::max(existingRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        const auto& incomingDominantRow = resolveCarrierFluidRow(catalog, dominantIncomingRow);
        const double incomingDominantDepth =
            std::max(0.0, largestIncomingFluid) / std::max(incomingDominantRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        if (existingDepth > minimumFluidVolumeDepthMeters || incomingDominantDepth <= minimumFluidVolumeDepthMeters) {
            chosenFluidRow = existingRowIndex;
        } else {
            drainIncompatibleTraceFluidBeforeInfiltration(existingSpan, chosenFluidRow, catalog,
                                                          drainedFluidByRowPerAreaInOut, drainedSolutesPerAreaInOut);
        }
    }

    for (std::uint32_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        if (rowIndex == chosenFluidRow) {
            continue;
        }
        drainedFluidByRowPerAreaInOut[rowIndex] += deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            drainedSolutesPerAreaInOut[speciesIndex] +=
                deposit.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex];
        }
    }

    stratifiedContinuum::detail::DetachedTalusDeposit singleFluidDeposit{};
    singleFluidDeposit.solidMassPerAreaKilogramsPerSquareMeter = deposit.solidMassPerAreaKilogramsPerSquareMeter;
    singleFluidDeposit.solidVolumeDepthMeters = deposit.solidVolumeDepthMeters;
    singleFluidDeposit.constituentSolidMassPerAreaKilogramsPerSquareMeter =
        deposit.constituentSolidMassPerAreaKilogramsPerSquareMeter;
    singleFluidDeposit.materialPropertyRowIndex = deposit.materialPropertyRowIndex;
    singleFluidDeposit.weightedTemperatureSum = deposit.weightedTemperatureSum;
    singleFluidDeposit.carrierFluidPropertyRowIndex = chosenFluidRow;
    singleFluidDeposit.carrierFluidMassPerAreaKilogramsPerSquareMeter =
        deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[chosenFluidRow];
    singleFluidDeposit.soluteMassPerAreaKilogramsPerSquareMeter =
        deposit.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[chosenFluidRow];

    double chosenRowDrainedFluid = 0.0;
    const double unflooredIdealThicknessMeters =
        singleFluidDeposit.solidVolumeDepthMeters / (1.0 - defaultTalusPorosityFraction);
    if (boundedIndex > 0U && !stratifiedContinuum::detail::isUnconsolidatedTalusSpan(columnSpans[boundedIndex - 1U]) &&
        unflooredIdealThicknessMeters < sliverMergeThicknessMeters) {
        auto& targetSpan = columnSpans[boundedIndex - 1U];
        const double previousTopMeters = targetSpan.topElevationMeters;
        const double maximumTopMeters = std::isfinite(ceilingCapElevationMeters)
                                            ? std::max(previousTopMeters, ceilingCapElevationMeters)
                                            : std::numeric_limits<double>::infinity();
        const double grownTopMeters = std::min(previousTopMeters + unflooredIdealThicknessMeters, maximumTopMeters);
        targetSpan.topElevationMeters = grownTopMeters;
        stratifiedContinuum::detail::absorbDepositIntoExistingSpan(targetSpan, singleFluidDeposit, grownTopMeters,
                                                                   false, catalog, drainedSolidPerAreaInOut,
                                                                   chosenRowDrainedFluid, drainedSolutesPerAreaInOut);
    } else {
        stratifiedContinuum::detail::depositTalusAtInsertionIndex(
            singleFluidDeposit, columnSpans, boundedIndex, basalElevationMeters, ceilingCapElevationMeters, catalog,
            drainedSolidPerAreaInOut, chosenRowDrainedFluid, drainedSolutesPerAreaInOut);
    }
    drainedFluidByRowPerAreaInOut[chosenFluidRow] += chosenRowDrainedFluid;
    deposit = MultiFluidDetachedDeposit{};
}

void canonicalizeColumnSpansWithPerRowDrain(
    StratifiedColumnSpanBucket& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut, std::array<double, maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) {
    std::uint32_t fluidRowMask = 0U;
    for (const auto& span : columnSpans) {
        fluidRowMask |= (1U << clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex));
    }
    if ((fluidRowMask & (fluidRowMask - 1U)) != 0U) {
        for (auto& span : columnSpans) {
            if (drainSpanSubThresholdTraceFluid(span, catalog, drainedFluidByRowPerAreaInOut,
                                                drainedSolutesPerAreaInOut)) {
                synchronizeSpanDerivedState(span, catalog);
            }
        }
    }

    std::array<double, maximumCarrierFluidRows> fluidBeforeByRow{};
    for (const auto& span : columnSpans) {
        fluidBeforeByRow[clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex)] +=
            std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
    }
    double canonicalDrainedFluid = 0.0;
    canonicalizeColumnSpans(columnSpans, catalog, drainedSolidPerAreaInOut, canonicalDrainedFluid,
                            drainedSolutesPerAreaInOut);

    std::array<double, maximumCarrierFluidRows> fluidAfterByRow{};
    for (const auto& span : columnSpans) {
        fluidAfterByRow[clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex)] +=
            std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
    }
    bool hasAnyUnexpectedRowGain = false;
    std::array<double, maximumCarrierFluidRows> positiveRowLosses{};
    double totalPositiveRowLoss = 0.0;
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        const double rowDelta = fluidBeforeByRow[rowIndex] - fluidAfterByRow[rowIndex];
        if (rowDelta < -1.0e-18) {
            hasAnyUnexpectedRowGain = true;
        } else if (rowDelta > 0.0) {
            positiveRowLosses[rowIndex] = rowDelta;
            totalPositiveRowLoss += rowDelta;
        }
    }
    if (!hasAnyUnexpectedRowGain && totalPositiveRowLoss > 0.0) {
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            drainedFluidByRowPerAreaInOut[rowIndex] += positiveRowLosses[rowIndex];
        }
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
