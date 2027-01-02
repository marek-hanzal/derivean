#include "column-hydrosphere/fn/RouteSteadyStateCatchmentDrainage.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/HydrosphereRoutingWorkspace.hpp"
#include "column-hydrosphere/fn/PropagateCatchmentBasinOverflow.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMergeInternal.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

void routeSteadyStateCatchmentDrainage(const planetColumns::PlanetColumns& columns,
                                       std::span<const std::uint8_t> subBoilingMask,
                                       std::span<const double> grossPrecipitationMetersPerSecond,
                                       std::span<const double> potentialEvaporationMetersPerSecond,
                                       std::span<const double> netRunoffSurplusMetersPerSecond,
                                       std::span<const double> budykoAridityIndex, bool hasActiveHydrology,
                                       ColumnHydrologicDrainageSnapshot& snapshotInOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    auto& routingWorkspace = acquireThreadLocalHydrosphereRoutingWorkspace();
    scratchMemory::ScopedPooledWorkspace<HydrosphereRoutingWorkspace> pooledRoutingWorkspace(routingWorkspace,
                                                                                             cellCount);
    auto& mergeTree = routingWorkspace.mergeTree;
    buildDepressionMergeTreeInto(grid, columns.elevationMeters, {}, mergeTree);
    const std::size_t nodeCount = mergeTree.nodes.size();

    scratchMemory::ScopedPooledVector<std::uint8_t> isStandingWaterScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> catchmentAreaScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> runoffDischargeScratch(cellCount);
    auto& isStandingWater = isStandingWaterScratch.get();
    auto& catchmentArea = catchmentAreaScratch.get();
    auto& runoffDischarge = runoffDischargeScratch.get();
    isStandingWater.assign(cellCount, 0U);
    catchmentArea.assign(cellCount, 0.0);
    runoffDischarge.assign(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        const bool standingWater = columns.waterMassKilograms[cellIndex] > 0.0;
        isStandingWater[cellIndex] = standingWater ? 1U : 0U;
        catchmentArea[cellIndex] = cellArea;
        if (hasActiveHydrology && !standingWater && subBoilingMask[cellIndex] != 0U) {
            runoffDischarge[cellIndex] = cellArea * std::max(0.0, netRunoffSurplusMetersPerSecond[cellIndex]);
        }
    }

    // 1. Reverse sweep over ascending sortedCellIndices (high -> low) for exact steepest-descent DAG accumulation.
    for (std::size_t reverseIndex = mergeTree.sortedCellIndices.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t cellIndex = mergeTree.sortedCellIndices[reverseIndex - 1U];
        if (isStandingWater[cellIndex] != 0U) {
            continue;
        }
        const std::uint32_t receiver = mergeTree.downslopeReceiverCellIndices[cellIndex];
        if (receiver == invalidHydrologicCellIndex || receiver == cellIndex) {
            continue;
        }
        catchmentArea[receiver] += catchmentArea[cellIndex];
        runoffDischarge[receiver] += runoffDischarge[cellIndex];
        const core::Vector3Double chord =
            core::subtractVectors(grid.cellDirections[receiver], grid.cellDirections[cellIndex]);
        const double east = core::computeDotProduct(chord, grid.cellEastTangents[cellIndex]);
        const double north = core::computeDotProduct(chord, grid.cellNorthTangents[cellIndex]);
        const double length = std::hypot(east, north);
        if (length > 1.0e-12) {
            snapshotInOut.downhillFlowEast[cellIndex] = static_cast<float>(east / length);
            snapshotInOut.downhillFlowNorth[cellIndex] = static_cast<float>(north / length);
        }
    }

    // 2. Route overflowing closed-basin discharge across merge-tree spill saddles using basin evaporative balance.
    scratchMemory::ScopedPooledVector<std::uint32_t> activeOwnerScratch(nodeCount);
    auto& activeOwner = activeOwnerScratch.get();
    activeOwner.resize(nodeCount);
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        activeOwner[nodeIndex] = nodeIndex;
    }
    scratchMemory::ScopedPooledVector<std::uint8_t> nodeOverflowedScratch(nodeCount);
    auto& nodeOverflowed = nodeOverflowedScratch.get();
    nodeOverflowed.assign(nodeCount, 0U);
    if (hasActiveHydrology && nodeCount > 0U) {
        propagateCatchmentBasinOverflow(columns, mergeTree, subBoilingMask, isStandingWater,
                                        grossPrecipitationMetersPerSecond, potentialEvaporationMetersPerSecond,
                                        catchmentArea, runoffDischarge, activeOwner, nodeOverflowed);
    }

    // 3. Export catchment area, runoff discharge, and continuous endorheic closed-basin evaporite potential.
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        snapshotInOut.catchmentAreaSquareMeters[cellIndex] = static_cast<float>(catchmentArea[cellIndex]);
        snapshotInOut.runoffDischargeCubicMetersPerSecond[cellIndex] = static_cast<float>(runoffDischarge[cellIndex]);
        if (!hasActiveHydrology || subBoilingMask[cellIndex] == 0U ||
            planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[cellIndex],
                                                               columns.surfaceLiquidFraction[cellIndex],
                                                               columns.lithosphereThicknessMeters[cellIndex])) {
            continue;
        }
        const std::uint32_t pitCell = mergeTree.leafPitCellIndices[cellIndex];
        if (pitCell == invalidHydrologicCellIndex) {
            continue;
        }
        const std::uint32_t leafNode = mergeTree.pitCellToLeafNodeIndices[pitCell];
        if (leafNode == invalidDepressionNodeIndex) {
            continue;
        }
        const std::uint32_t activeBasin = findActiveBasinOwner(activeOwner, leafNode);
        const DepressionTreeNode& basinNode = mergeTree.nodes[activeBasin];
        if (nodeOverflowed[activeBasin] != 0U || basinNode.parentNodeIndex == invalidDepressionNodeIndex ||
            !std::isfinite(basinNode.spillElevationMeters)) {
            continue;
        }
        const double depressionDepth = basinNode.spillElevationMeters - basinNode.minimumElevationMeters;
        const double cellElevation = columns.elevationMeters[cellIndex];
        if (!(depressionDepth > 1.0) || !(cellElevation < basinNode.spillElevationMeters)) {
            continue;
        }
        const double floorScale =
            std::max(std::min(0.40 * depressionDepth, evaporiteMaximumBasinFloorThicknessMeters), 10.0);
        const double heightAboveFloor = std::max(0.0, cellElevation - basinNode.minimumElevationMeters);
        const double floorProximity = 1.0 - math::evaluateSmoothStep(0.0, floorScale, heightAboveFloor);
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double waterDepthMeters = columns.waterMassKilograms[cellIndex] / (area * waterDensity);
        const double shallowWaterFactor =
            1.0 - math::evaluateSmoothStep(0.0, evaporiteShallowWaterCeilingMeters, waterDepthMeters);
        const double aridityFactor = math::evaluateSmoothStep(1.0, 3.0, budykoAridityIndex[cellIndex]);
        const double seaIceCover = cellIndex < columns.surfaceIceFraction.size()
                                       ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                       : 0.0;
        const double unfrozenFactor =
            (1.0 - seaIceCover) * math::evaluateSmoothStep(sublimationPhaseTransitionLowerKelvin, 275.15,
                                                           columns.surfaceTemperatureKelvin[cellIndex]);
        snapshotInOut.closedBasinEvaporiteIndex[cellIndex] = static_cast<float>(
            std::clamp(floorProximity * shallowWaterFactor * aridityFactor * unfrozenFactor, 0.0, 1.0));
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
