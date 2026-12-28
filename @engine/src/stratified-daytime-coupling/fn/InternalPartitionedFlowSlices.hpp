#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

inline void preparePhysicalFlowSlice(
    const surfaceFlowPatch::LocalSurfaceFlowPatch& patch,
    const std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& fullSolutes,
    simulation::surfaceFlow::SurfaceFlowState& sliceStateOut,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& sliceSolutesOut) {
    sliceStateOut = patch.state;
    sliceSolutesOut = fullSolutes;
}

[[nodiscard]] inline double computeWeightedCellSum(const std::vector<double>& cellValues,
                                                   const std::vector<double>& tileFlowCellShares) noexcept {
    const std::size_t cellCount = std::min(cellValues.size(), tileFlowCellShares.size());
    world::CompensatedSum sum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double share = std::clamp(tileFlowCellShares[cellIndex], 0.0, 1.0);
        if (share > 0.0 && cellValues[cellIndex] > 0.0) {
            world::accumulate(sum, share * cellValues[cellIndex]);
        }
    }
    return world::combined(sum);
}

[[nodiscard]] inline double computeTileGeneralPartitionWeight(const std::vector<double>& withdrawnByCell,
                                                              const std::vector<double>& depositedByCell,
                                                              const std::vector<double>& tileFlowCellShares) noexcept {
    const std::size_t cellCount = std::min({withdrawnByCell.size(), depositedByCell.size(), tileFlowCellShares.size()});
    world::CompensatedSum weightedSum{};
    world::CompensatedSum unweightedSum{};
    world::CompensatedSum coveredShareSum{};
    std::size_t coveredCellCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double share = std::clamp(tileFlowCellShares[cellIndex], 0.0, 1.0);
        if (share > 0.0) {
            world::accumulate(coveredShareSum, share);
            ++coveredCellCount;
        }
        const double cellExchange =
            std::max(0.0, withdrawnByCell[cellIndex]) + std::max(0.0, depositedByCell[cellIndex]);
        if (cellExchange > 0.0) {
            world::accumulate(weightedSum, share * cellExchange);
            world::accumulate(unweightedSum, cellExchange);
        }
    }
    const double totalExchange = world::combined(unweightedSum);
    if (totalExchange > 0.0) {
        return std::clamp(world::combined(weightedSum) / totalExchange, 0.0, 1.0);
    }
    if (coveredCellCount > 0U) {
        return std::clamp(world::combined(coveredShareSum) / static_cast<double>(coveredCellCount), 0.0, 1.0);
    }
    return 1.0;
}

inline void recombinePartitionedSurfaceFlowSlices(
    surfaceFlowPatch::LocalSurfaceFlowPatch& patch,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& fullSolutes,
    const MultiTileSurfaceFlowPartition& partition,
    const std::vector<simulation::surfaceFlow::SurfaceFlowState>& sliceStates,
    const std::vector<std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>>&
        sliceSolutes,
    const std::vector<std::uint8_t>& tileStepAcceptedFlags, bool& bedElevationModifiedOut) {
    const std::size_t cellCount = patch.state.cells.size();
    const std::size_t tileCount = sliceStates.size();
    std::uint32_t wetCellCount = 0U;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
        if (partition.cellCoveredByAnyTile[cellIndex] != 0U) {
            const double cellAreaSquareMeters = std::max(patch.sharedGraph->cellAreasSquareMeters[cellIndex], 1.0e-12);
            double acceptedCoveredShare = 0.0;
            for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                if (tileIndex < tileStepAcceptedFlags.size() && tileStepAcceptedFlags[tileIndex] != 0U) {
                    acceptedCoveredShare += std::clamp(partition.flowCellShareByTile[tileIndex][cellIndex], 0.0, 1.0);
                }
            }
            if (acceptedCoveredShare > 0.0) {
                const double uncoveredShare = std::max(0.0, 1.0 - acceptedCoveredShare);
                const double initialVolume = std::max(0.0, cell.mobileDepthMeters) * cellAreaSquareMeters;
                const double initialMass = initialVolume * std::max(cell.densityKilogramsPerCubicMeter, 1.0);
                world::CompensatedSum totalVolumeSum{};
                world::CompensatedSum totalMassSum{};
                world::CompensatedSum totalThermalMassSum{};
                world::CompensatedSum bedDeltaSum{};
                std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
                    totalSolutePerAreaSums{};
                if (uncoveredShare > 0.0) {
                    world::accumulate(totalVolumeSum, uncoveredShare * initialVolume);
                    world::accumulate(totalMassSum, uncoveredShare * initialMass);
                    world::accumulate(totalThermalMassSum, uncoveredShare * initialMass * cell.temperatureKelvin);
                    for (std::size_t speciesIndex = 0U;
                         speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                        world::accumulate(totalSolutePerAreaSums[speciesIndex],
                                          uncoveredShare * std::max(0.0, fullSolutes[cellIndex][speciesIndex]));
                    }
                }
                for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                    if (tileIndex >= tileStepAcceptedFlags.size() || tileStepAcceptedFlags[tileIndex] == 0U) {
                        continue;
                    }
                    const double share = std::clamp(partition.flowCellShareByTile[tileIndex][cellIndex], 0.0, 1.0);
                    if (!(share > 0.0)) {
                        continue;
                    }
                    const auto& sliceCell = sliceStates[tileIndex].cells[cellIndex];
                    const double sliceVolume = std::max(0.0, sliceCell.mobileDepthMeters) * cellAreaSquareMeters;
                    const double sliceMass = sliceVolume * std::max(sliceCell.densityKilogramsPerCubicMeter, 1.0);
                    world::accumulate(totalVolumeSum, share * sliceVolume);
                    world::accumulate(totalMassSum, share * sliceMass);
                    world::accumulate(totalThermalMassSum, share * sliceMass * sliceCell.temperatureKelvin);
                    world::accumulate(bedDeltaSum, share * (sliceCell.bedElevationMeters - cell.bedElevationMeters));
                    for (std::size_t speciesIndex = 0U;
                         speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                        world::accumulate(totalSolutePerAreaSums[speciesIndex],
                                          share * std::max(0.0, sliceSolutes[tileIndex][cellIndex][speciesIndex]));
                    }
                }

                const double totalVolume = world::combined(totalVolumeSum);
                const double totalMass = world::combined(totalMassSum);
                if (totalVolume > 0.0 && totalMass > 0.0) {
                    cell.mobileDepthMeters = totalVolume / cellAreaSquareMeters;
                    cell.densityKilogramsPerCubicMeter = totalMass / totalVolume;
                    cell.temperatureKelvin = std::max(world::combined(totalThermalMassSum) / totalMass,
                                                      stratifiedContinuum::minimumTemperatureKelvin);
                    const double meltingWidth = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
                    cell.liquidMassFraction =
                        meltingWidth > 1.0e-6
                            ? std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) / meltingWidth, 0.0,
                                         1.0)
                            : ((cell.temperatureKelvin >= cell.solidusTemperatureKelvin) ? 1.0 : 0.0);
                } else {
                    cell.mobileDepthMeters = 0.0;
                }
                for (std::size_t speciesIndex = 0U;
                     speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    fullSolutes[cellIndex][speciesIndex] = world::combined(totalSolutePerAreaSums[speciesIndex]);
                }
                const double combinedBedDelta = world::combined(bedDeltaSum);
                if (std::isfinite(combinedBedDelta) &&
                    std::abs(combinedBedDelta) > minimumCoupledBedElevationChangeMeters) {
                    cell.bedElevationMeters += combinedBedDelta;
                    bedElevationModifiedOut = true;
                }
                if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
                    patch.cellSkinTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
                }
            }
        }
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            ++wetCellCount;
        }
    }
    patch.wetCellCount = wetCellCount;
    patch.hasActiveMobileFlow = (wetCellCount > 0U);
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
