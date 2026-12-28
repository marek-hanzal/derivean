#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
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

struct DetachedTalusDeposit {
    double solidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double solidVolumeDepthMeters = 0.0;
    double carrierFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> soluteMassPerAreaKilogramsPerSquareMeter{};
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double weightedTemperatureSum = 0.0;

    [[nodiscard]] bool hasAnyMass() const noexcept {
        if (solidMassPerAreaKilogramsPerSquareMeter > 0.0 || carrierFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
            return true;
        }
        for (const double soluteMass : soluteMassPerAreaKilogramsPerSquareMeter) {
            if (soluteMass > 0.0) {
                return true;
            }
        }
        return false;
    }
};

struct DirectionalLateralTalusDrop {
    DetachedTalusDeposit deposit{};
    double dropElevationMeters = std::numeric_limits<double>::infinity();
};

inline void accumulateDetachedMatter(
    DetachedTalusDeposit& deposit, const StratifiedColumnSpan& sourceSpan, double solidMassRemoved,
    double fluidMassRemoved, const std::array<double, maximumReactiveSoluteSpeciesCount>& soluteMassRemoved) noexcept {
    if (solidMassRemoved <= 0.0 && fluidMassRemoved <= 0.0) {
        return;
    }
    const double sourceDensity = std::max(sourceSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    if (solidMassRemoved > deposit.solidMassPerAreaKilogramsPerSquareMeter) {
        deposit.materialPropertyRowIndex = sourceSpan.materialPropertyRowIndex;
    }
    if (fluidMassRemoved > deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter) {
        deposit.carrierFluidPropertyRowIndex = sourceSpan.poreFluid.carrierFluidPropertyRowIndex;
    }
    deposit.solidMassPerAreaKilogramsPerSquareMeter += solidMassRemoved;
    deposit.solidVolumeDepthMeters += solidMassRemoved / sourceDensity;
    deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter += fluidMassRemoved;
    deposit.weightedTemperatureSum += solidMassRemoved * sourceSpan.temperatureKelvin;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] += soluteMassRemoved[speciesIndex];
    }
}

inline void absorbDepositIntoExistingSpan(
    StratifiedColumnSpan& targetSpan, const DetachedTalusDeposit& deposit, double ceilingCapElevationMeters,
    bool allowVerticalGrowth, const StratifiedContinuumMaterialCatalog& catalog, double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
    const double existingSolidVolume = targetSpan.solidMassKilogramsPerSquareMeter /
                                       std::max(targetSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    const double combinedSolidVolume = existingSolidVolume + deposit.solidVolumeDepthMeters;
    const double existingSolidMass = targetSpan.solidMassKilogramsPerSquareMeter;
    targetSpan.solidMassKilogramsPerSquareMeter += deposit.solidMassPerAreaKilogramsPerSquareMeter;
    if (combinedSolidVolume > 1.0e-12) {
        targetSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
            targetSpan.solidMassKilogramsPerSquareMeter / combinedSolidVolume;
    }
    if (targetSpan.solidMassKilogramsPerSquareMeter > 0.0) {
        targetSpan.temperatureKelvin =
            (existingSolidMass * targetSpan.temperatureKelvin + deposit.weightedTemperatureSum) /
            targetSpan.solidMassKilogramsPerSquareMeter;
    }
    if (allowVerticalGrowth) {
        const double idealThicknessMeters =
            std::max(combinedSolidVolume / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);
        const double maximumTopMeters = std::isfinite(ceilingCapElevationMeters)
                                            ? std::max(targetSpan.topElevationMeters, ceilingCapElevationMeters)
                                            : std::numeric_limits<double>::infinity();
        targetSpan.topElevationMeters =
            std::min(targetSpan.bottomElevationMeters + idealThicknessMeters, maximumTopMeters);
    }
    targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter +=
        deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        targetSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
            deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex];
    }
    const double updatedThickness =
        std::max(targetSpan.topElevationMeters - targetSpan.bottomElevationMeters, minimumSpanThicknessMeters);
    synchronizeSpanDerivedState(targetSpan, catalog);
    expelExcessFluidFromReducedPoreSpace(targetSpan, catalog, updatedThickness, drainedFluidPerAreaInOut,
                                         drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(targetSpan, catalog);
}

// Inserts detached talus strictly onto the floor at insertionIndex, merging into an existing unconsolidated floor
// talus span when present and remaining strictly below ceilingCapElevationMeters.
inline void depositTalusAtInsertionIndex(
    DetachedTalusDeposit& deposit, std::vector<StratifiedColumnSpan>& columnSpans, std::size_t insertionIndex,
    double basalElevationMeters, double ceilingCapElevationMeters, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut, double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) {
    if (!deposit.hasAnyMass()) {
        return;
    }
    const std::size_t boundedIndex = std::min(insertionIndex, columnSpans.size());
    if (deposit.solidMassPerAreaKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
        drainedSolidPerAreaInOut += deposit.solidMassPerAreaKilogramsPerSquareMeter;
        drainedFluidPerAreaInOut += deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            drainedSolutePerAreaInOut[speciesIndex] += deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex];
        }
        deposit = DetachedTalusDeposit{};
        return;
    }

    if (boundedIndex > 0U) {
        StratifiedColumnSpan& floorSpan = columnSpans[boundedIndex - 1U];
        const bool isExistingUnconsolidatedTalus =
            floorSpan.cementationFraction <= 1.0e-9 && floorSpan.brittleDamageFraction >= 1.0 - 1.0e-6;
        if (isExistingUnconsolidatedTalus) {
            absorbDepositIntoExistingSpan(floorSpan, deposit, ceilingCapElevationMeters, true, catalog,
                                          drainedFluidPerAreaInOut, drainedSolutePerAreaInOut);
            deposit = DetachedTalusDeposit{};
            return;
        }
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
                                          catalog, drainedFluidPerAreaInOut, drainedSolutePerAreaInOut);
        } else {
            drainedSolidPerAreaInOut += deposit.solidMassPerAreaKilogramsPerSquareMeter;
            drainedFluidPerAreaInOut += deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                drainedSolutePerAreaInOut[speciesIndex] +=
                    deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex];
            }
        }
        deposit = DetachedTalusDeposit{};
        return;
    }

    const double placedThicknessMeters = std::min(idealTalusThicknessMeters, availableGapHeightMeters);
    StratifiedColumnSpan talusSpan{};
    talusSpan.bottomElevationMeters = floorElevationMeters;
    talusSpan.topElevationMeters = floorElevationMeters + placedThicknessMeters;
    talusSpan.materialPropertyRowIndex = deposit.materialPropertyRowIndex;
    talusSpan.solidMassKilogramsPerSquareMeter = deposit.solidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        deposit.solidVolumeDepthMeters > 1.0e-12
            ? (deposit.solidMassPerAreaKilogramsPerSquareMeter / deposit.solidVolumeDepthMeters)
            : resolveSolidMaterialRow(catalog, deposit.materialPropertyRowIndex)
                  .solidGrainDensityKilogramsPerCubicMeter;
    talusSpan.cementationFraction = 0.0;
    talusSpan.brittleDamageFraction = 1.0;
    talusSpan.temperatureKelvin = deposit.weightedTemperatureSum / deposit.solidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.poreFluid.carrierFluidPropertyRowIndex = deposit.carrierFluidPropertyRowIndex;
    talusSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
        deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter = deposit.soluteMassPerAreaKilogramsPerSquareMeter;

    synchronizeSpanDerivedState(talusSpan, catalog);
    expelExcessFluidFromReducedPoreSpace(talusSpan, catalog, placedThicknessMeters, drainedFluidPerAreaInOut,
                                         drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(talusSpan, catalog);

    columnSpans.insert(columnSpans.begin() + static_cast<std::ptrdiff_t>(boundedIndex), talusSpan);
    deposit = DetachedTalusDeposit{};
}

} // namespace derivean::engine::stratifiedContinuum::detail
