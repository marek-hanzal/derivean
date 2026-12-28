#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/EvaluateFluvialElevationCap.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-erosion/schema/FluvialSedimentPacket.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnErosion::detail {

// Routes excess river-mouth or terminal-sink sediment conservatively outward across adjacent deeper submerged shelf
// columns (or lowest adjacent dry basin columns for waterless terminal sinks), respecting each column's elevation
// ceiling so alluvial/delta deposition never creates artificial spikes or inverts river slopes.
inline void distributeSinkOverflowAcrossBasin(const planetColumns::PlanetColumns& columns,
                                              const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
                                              std::uint32_t originCellIndex, bool submergedOnly,
                                              double donorCeilingElevationMeters, FluvialSedimentPacket& remainingInOut,
                                              ColumnErosionWorkspace& workspace) noexcept {
    if (!remainingInOut.hasAnyMassOrEnergy()) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    ++workspace.currentSinkOverflowEpoch;
    if (workspace.currentSinkOverflowEpoch == 0U) {
        std::fill(workspace.sinkOverflowVisitedEpoch.begin(), workspace.sinkOverflowVisitedEpoch.end(), 0U);
        workspace.currentSinkOverflowEpoch = 1U;
    }
    const std::uint32_t epoch = workspace.currentSinkOverflowEpoch;

    constexpr std::size_t maximumOverflowCellsVisited = 128U;
    std::array<std::uint32_t, maximumOverflowCellsVisited> overflowQueue{};
    std::size_t readCursor = 0U;
    std::size_t writeCursor = 0U;
    workspace.sinkOverflowVisitedEpoch[originCellIndex] = epoch;
    overflowQueue[writeCursor++] = originCellIndex;

    std::uint32_t deepestFallbackCell = originCellIndex;
    double deepestFallbackElevation = std::numeric_limits<double>::infinity();

    while (readCursor < writeCursor && remainingInOut.hasAnyMassOrEnergy()) {
        const std::uint32_t currentCell = overflowQueue[readCursor++];
        const double cellArea = std::max(grid.cellAreasSquareMeters[currentCell], 1.0);
        const double projectedElevation =
            computeColumnCurrentProjectedElevationMeters(columns, workspace, currentCell, cellArea);
        if (currentCell != originCellIndex && projectedElevation < deepestFallbackElevation) {
            deepestFallbackElevation = projectedElevation;
            deepestFallbackCell = currentCell;
        }
        if (currentCell != originCellIndex) {
            double cellCeiling = donorCeilingElevationMeters;
            if (columns.waterMassKilograms[currentCell] > 0.0) {
                const double cellWaterDepth = columns.waterMassKilograms[currentCell] / (cellArea * waterDensity);
                const double cellSeaLevel = columns.elevationMeters[currentCell] + cellWaterDepth;
                cellCeiling = std::min(cellCeiling, cellSeaLevel);
            }
            const double cappedScale = computeReceiverElevationCappedDepositionScale(
                columns, workspace, currentCell, cellArea, remainingInOut.basaltKilograms,
                remainingInOut.felsicKilograms, cellCeiling, remainingInOut.coarseKilograms,
                remainingInOut.fineKilograms, remainingInOut.carbonateKilograms);
            if (cappedScale > 0.0) {
                depositScaledFractionOfPacketToCell(workspace, currentCell, cappedScale, remainingInOut);
                if (!remainingInOut.hasAnyMassOrEnergy()) {
                    return;
                }
            }
        }

        if (writeCursor >= maximumOverflowCellsVisited) {
            continue;
        }
        std::array<std::uint32_t, 6U> candidateNeighbors{};
        std::size_t candidateCount = 0U;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[currentCell][slot];
            if (neighborIndex >= cellCount || workspace.sinkOverflowVisitedEpoch[neighborIndex] == epoch) {
                continue;
            }
            if (submergedOnly && (!(columns.waterMassKilograms[neighborIndex] > 0.0) ||
                                  climateContext.subBoilingMask[neighborIndex] == 0U)) {
                continue;
            }
            candidateNeighbors[candidateCount++] = neighborIndex;
        }
        std::sort(candidateNeighbors.begin(), candidateNeighbors.begin() + static_cast<std::ptrdiff_t>(candidateCount),
                  [&](std::uint32_t leftCell, std::uint32_t rightCell) noexcept {
                      const double leftElevation = columns.elevationMeters[leftCell];
                      const double rightElevation = columns.elevationMeters[rightCell];
                      return (leftElevation < rightElevation) ||
                             (leftElevation == rightElevation && leftCell < rightCell);
                  });
        for (std::size_t index = 0U; index < candidateCount && writeCursor < maximumOverflowCellsVisited; ++index) {
            const std::uint32_t neighborIndex = candidateNeighbors[index];
            workspace.sinkOverflowVisitedEpoch[neighborIndex] = epoch;
            overflowQueue[writeCursor++] = neighborIndex;
        }
    }

    if (remainingInOut.hasAnyMassOrEnergy()) {
        // Exact mass/energy conservation closure if an isolated small lake or bounded dry depression completely fills:
        // deposit any tiny remainder onto the deepest reachable basin floor column.
        depositScaledFractionOfPacketToCell(workspace, deepestFallbackCell, 1.0, remainingInOut);
    }
}

inline void depositCappedSedimentAtSinkOrRiverMouth(
    const planetColumns::PlanetColumns& columns,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, std::uint32_t cellIndex,
    bool isSubmerged, FluvialSedimentPacket incoming, ColumnErosionWorkspace& workspace) noexcept {
    if (!incoming.hasAnyMassOrEnergy()) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
    const double donorCeiling = workspace.minimumDonorPostIncisionElevationMeters[cellIndex];

    if (!isSubmerged) {
        const double cappedScale = computeReceiverElevationCappedDepositionScale(
            columns, workspace, cellIndex, cellArea, incoming.basaltKilograms, incoming.felsicKilograms, donorCeiling,
            incoming.coarseKilograms, incoming.fineKilograms, incoming.carbonateKilograms);
        if (cappedScale > 0.0) {
            depositScaledFractionOfPacketToCell(workspace, cellIndex, cappedScale, incoming);
        }
        if (incoming.hasAnyMassOrEnergy()) {
            distributeSinkOverflowAcrossBasin(columns, climateContext, cellIndex, false, donorCeiling, incoming,
                                              workspace);
        }
        return;
    }

    // Eroded terrestrial soil entering a submerged ocean or lake mouth converts cleanly into marine fine mud.
    if (incoming.soilKilograms > 0.0) {
        incoming.fineKilograms += incoming.soilKilograms;
        incoming.soilKilograms = 0.0;
    }

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double mouthWaterDepth = columns.waterMassKilograms[cellIndex] / (cellArea * waterDensity);
    const double mouthSeaLevel = columns.elevationMeters[cellIndex] + mouthWaterDepth;
    const double mouthCeiling = std::min(donorCeiling, mouthSeaLevel);

    const double mouthUnloadedElevation = workspace.unloadedBedrockElevationMeters[cellIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    std::array<std::uint32_t, 6U> eligibleNeighbors{};
    std::array<double, 6U> neighborWeights{};
    std::size_t eligibleCount = 0U;
    double totalWeight = 0.0;

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= cellCount || !(columns.waterMassKilograms[neighborIndex] > 0.0) ||
            climateContext.subBoilingMask[neighborIndex] == 0U) {
            continue;
        }
        const double neighborUnloadedElevation = workspace.unloadedBedrockElevationMeters[neighborIndex];
        if (neighborUnloadedElevation > mouthUnloadedElevation + 1.0e-6) {
            continue;
        }
        const double depthAdvantage =
            std::max(0.0, mouthUnloadedElevation - neighborUnloadedElevation) / coastalDeltaShelfDepthWeightScaleMeters;
        const double weight = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0) * (1.0 + depthAdvantage);
        eligibleNeighbors[eligibleCount] = neighborIndex;
        neighborWeights[eligibleCount] = weight;
        totalWeight += weight;
        ++eligibleCount;
    }

    // 1. Prograding submarine shelf fan split (coarse 25% / fine 55%) onto adjacent deeper wet shelf cells, each capped
    //    against its own sea-level accommodation space.
    if (eligibleCount > 0U && totalWeight > 0.0) {
        const double incomingSilicate = incoming.basaltKilograms + incoming.felsicKilograms;
        const FluvialSedimentPacket initialIncoming = incoming;
        for (std::size_t index = 0U; index < eligibleCount; ++index) {
            const std::uint32_t neighborIndex = eligibleNeighbors[index];
            const double normalizedWeight = neighborWeights[index] / totalWeight;
            const double rawCoarse =
                initialIncoming.coarseKilograms * (coastalDeltaCoarseAdjacentShelfSplitFraction * normalizedWeight);
            const double rawFine =
                initialIncoming.fineKilograms * (coastalDeltaFineAdjacentShelfSplitFraction * normalizedWeight);
            const double rawSilicateShare = incomingSilicate > 0.0
                                                ? std::clamp((rawCoarse + rawFine) / incomingSilicate, 0.0, 1.0)
                                                : (coastalDeltaAdjacentShelfSplitFraction * normalizedWeight);
            const double rawBasalt =
                std::min(incoming.basaltKilograms, initialIncoming.basaltKilograms * rawSilicateShare);
            const double rawFelsic =
                std::min(incoming.felsicKilograms, initialIncoming.felsicKilograms * rawSilicateShare);
            const double neighborArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
            const double neighborWaterDepth = columns.waterMassKilograms[neighborIndex] / (neighborArea * waterDensity);
            const double neighborCeiling =
                std::min(donorCeiling, columns.elevationMeters[neighborIndex] + neighborWaterDepth);
            const double shelfScale = computeReceiverElevationCappedDepositionScale(
                columns, workspace, neighborIndex, neighborArea, rawBasalt, rawFelsic, neighborCeiling, rawCoarse,
                rawFine,
                initialIncoming.carbonateKilograms * (coastalDeltaAdjacentShelfSplitFraction * normalizedWeight));
            if (!(shelfScale > 0.0)) {
                continue;
            }
            const double neighborBasalt = rawBasalt * shelfScale;
            const double neighborFelsic = rawFelsic * shelfScale;
            const double neighborEnergy =
                std::min(incoming.energyJoules, initialIncoming.energyJoules * rawSilicateShare * shelfScale);
            const double neighborCoarse = std::min(incoming.coarseKilograms, rawCoarse * shelfScale);
            const double neighborFine = std::min(incoming.fineKilograms, rawFine * shelfScale);
            const double neighborCarbonate =
                std::min(incoming.carbonateKilograms, initialIncoming.carbonateKilograms *
                                                          (coastalDeltaAdjacentShelfSplitFraction * normalizedWeight) *
                                                          shelfScale);
            addDepositedSedimentLoadToCell(workspace, neighborIndex, neighborBasalt, neighborFelsic, neighborEnergy,
                                           neighborCoarse, neighborFine, neighborCarbonate);
            incoming.basaltKilograms = std::max(0.0, incoming.basaltKilograms - neighborBasalt);
            incoming.felsicKilograms = std::max(0.0, incoming.felsicKilograms - neighborFelsic);
            incoming.energyJoules = std::max(0.0, incoming.energyJoules - neighborEnergy);
            incoming.coarseKilograms = std::max(0.0, incoming.coarseKilograms - neighborCoarse);
            incoming.fineKilograms = std::max(0.0, incoming.fineKilograms - neighborFine);
            incoming.carbonateKilograms = std::max(0.0, incoming.carbonateKilograms - neighborCarbonate);
        }
    }

    // 2. Deposit river-mouth delta topset strictly up to min(donorPostIncision, mouthSeaLevel), then route any excess
    //    suspended load offshore down the submerged bathymetric gradient.
    const double mouthScale = computeReceiverElevationCappedDepositionScale(
        columns, workspace, cellIndex, cellArea, incoming.basaltKilograms, incoming.felsicKilograms, mouthCeiling,
        incoming.coarseKilograms, incoming.fineKilograms, incoming.carbonateKilograms);
    if (mouthScale > 0.0) {
        depositScaledFractionOfPacketToCell(workspace, cellIndex, mouthScale, incoming);
    }
    if (incoming.hasAnyMassOrEnergy()) {
        distributeSinkOverflowAcrossBasin(columns, climateContext, cellIndex, true, donorCeiling, incoming, workspace);
    }
}

} // namespace derivean::simulation::columnErosion::detail
