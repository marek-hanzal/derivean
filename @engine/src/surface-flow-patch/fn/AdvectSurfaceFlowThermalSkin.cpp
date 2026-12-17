// Cohesive conservative thermal-skin energy anomaly advection (~305 lines): pre-step capture, 3-pass parallel
// CSR cell-gather advection with exact opposite-sign flux conservation, and two-layer energy totals.
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr std::size_t parallelSkinAdvectionCellChunkSize = 1024U;
constexpr std::size_t parallelSkinAdvectionEdgeChunkSize = 2048U;

[[nodiscard]] double computeCellBoundarySkinEnergyDeltaJoules(
    const SurfaceFlowGraph& graph, const SurfaceFlowWorkspace& workspace, const PreStepThermalSkinSnapshot& snapshot,
    std::span<const SurfaceFlowCellState> cells, std::span<const double> perTileAmbientSkinRatios,
    std::size_t cellsPerTile, std::size_t cellIndex) noexcept {
    const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
    const double preVolume = snapshot.mobileVolumesCubicMeters[cellIndex];
    if (boundaryVolume == 0.0 || !(preVolume > 0.0)) {
        return 0.0;
    }
    if (boundaryVolume < 0.0) {
        const double totalOutflow = snapshot.cellOutflowVolumesCubicMeters[cellIndex];
        const double outflowScale = totalOutflow > preVolume ? (preVolume / totalOutflow) : 1.0;
        const double outflowFraction = (-boundaryVolume / preVolume) * outflowScale;
        return -outflowFraction * snapshot.skinEnergyAnomaliesJoules[cellIndex];
    }
    // Incoming ocean across open outer boundaries arrives already cooled to the planet's co-evolved
    // quiescent radiative skin temperature rather than unchilled bulk magma temperature.
    const double inflowFraction = std::min(1.0, boundaryVolume / preVolume);
    double incomingAnomalyJoules = snapshot.skinEnergyAnomaliesJoules[cellIndex];
    if (cellsPerTile > 0U && cellIndex < cells.size()) {
        const std::size_t tileIndex = cellIndex / cellsPerTile;
        if (tileIndex < perTileAmbientSkinRatios.size() && perTileAmbientSkinRatios[tileIndex] > 0.0 &&
            perTileAmbientSkinRatios[tileIndex] < 1.0) {
            const auto& cell = cells[cellIndex];
            if (cell.mobileDepthMeters > 0.0) {
                const double incomingSkinTemperature = std::clamp(
                    cell.temperatureKelvin * perTileAmbientSkinRatios[tileIndex], 1.0, cell.temperatureKelvin);
                const double skinThickness = computeRadiativeSkinThicknessMetersInline(cell.mobileDepthMeters);
                const double skinMass =
                    cell.densityKilogramsPerCubicMeter * skinThickness * graph.cellAreasSquareMeters[cellIndex];
                const double bulkSpecificEnergy = computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
                const double incomingSkinSpecificEnergy =
                    computeCellSpecificInternalEnergyInline(cell, incomingSkinTemperature);
                incomingAnomalyJoules = skinMass * (incomingSkinSpecificEnergy - bulkSpecificEnergy);
            }
        }
    }
    return inflowFraction * incomingAnomalyJoules;
}

} // namespace

void capturePreStepThermalSkinSnapshot(const LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& snapshotOut) {
    if (!patch.sharedGraph) {
        return;
    }
    const std::size_t cellCount = patch.state.cells.size();
    const bool hasSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == cellCount;
    snapshotOut.surfaceElevationsMeters.resize(cellCount);
    snapshotOut.mobileVolumesCubicMeters.resize(cellCount);
    snapshotOut.densitiesKilogramsPerCubicMeter.resize(cellCount);
    snapshotOut.skinEnergyAnomaliesJoules.resize(cellCount);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
        snapshotOut.surfaceElevationsMeters[cellIndex] = cell.bedElevationMeters + cell.mobileDepthMeters;
        snapshotOut.mobileVolumesCubicMeters[cellIndex] = cell.mobileDepthMeters * area;
        snapshotOut.densitiesKilogramsPerCubicMeter[cellIndex] = cell.densityKilogramsPerCubicMeter;
        if (cell.mobileDepthMeters > patch.solverConfiguration.wettingThresholdMeters && hasSkinTemperatures) {
            const double skinThickness = computeRadiativeSkinThicknessMetersInline(cell.mobileDepthMeters);
            const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
            const double bulkSpecificEnergy = computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
            const double skinSpecificEnergy =
                computeCellSpecificInternalEnergyInline(cell, patch.cellSkinTemperaturesKelvin[cellIndex]);
            snapshotOut.skinEnergyAnomaliesJoules[cellIndex] = skinMass * (skinSpecificEnergy - bulkSpecificEnergy);
        } else {
            snapshotOut.skinEnergyAnomaliesJoules[cellIndex] = 0.0;
        }
    }
}

double computeMeanWetTileSkinTemperatureRatio(std::span<const SurfaceFlowCellState> cells,
                                              std::span<const double> skinTemperaturesKelvin) noexcept {
    if (cells.empty() || skinTemperaturesKelvin.size() != cells.size()) {
        return 0.0;
    }
    double bulkSumKelvin = 0.0;
    double skinSumKelvin = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        const auto& cell = cells[cellIndex];
        if (cell.mobileDepthMeters <= 0.05 || cell.liquidMassFraction <= 0.1) {
            continue;
        }
        bulkSumKelvin += cell.temperatureKelvin;
        skinSumKelvin += skinTemperaturesKelvin[cellIndex];
    }
    if (!(bulkSumKelvin > 0.0) || !(skinSumKelvin > 0.0)) {
        return 0.0;
    }
    return std::clamp(skinSumKelvin / bulkSumKelvin, 0.0, 1.0);
}

void advectSkinEnergyAnomaliesConservatively(const SurfaceFlowGraph& graph, const SurfaceFlowWorkspace& workspace,
                                             PreStepThermalSkinSnapshot& snapshot,
                                             std::span<const SurfaceFlowCellState> cells,
                                             std::span<const double> perTileAmbientSkinRatios, std::size_t cellsPerTile,
                                             core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph.edges.size();
    snapshot.cellOutflowVolumesCubicMeters.resize(cellCount);
    snapshot.advectedSkinAnomaliesJoules.resize(cellCount);
    snapshot.edgeTransferredSkinEnergiesJoules.resize(edgeCount);
    snapshot.cellBoundarySkinEnergyDeltasJoules.resize(cellCount);

    const bool hasAdjacency = graph.cellEdgeOffsets.size() == cellCount + 1U &&
                              graph.cellEdgeIndices.size() == edgeCount * 2U &&
                              graph.cellEdgeSigns.size() == edgeCount * 2U;
    if (!hasAdjacency) {
        std::ranges::fill(snapshot.cellOutflowVolumesCubicMeters, 0.0);
        snapshot.advectedSkinAnomaliesJoules = snapshot.skinEnergyAnomaliesJoules;
        std::ranges::fill(snapshot.edgeTransferredSkinEnergiesJoules, 0.0);
        std::ranges::fill(snapshot.cellBoundarySkinEnergyDeltasJoules, 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            if (volumeFlux == 0.0) {
                continue;
            }
            const auto& edge = graph.edges[edgeIndex];
            const std::uint32_t donorIndex = volumeFlux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            snapshot.cellOutflowVolumesCubicMeters[donorIndex] += std::abs(volumeFlux);
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            if (boundaryVolume < 0.0) {
                snapshot.cellOutflowVolumesCubicMeters[cellIndex] += -boundaryVolume;
            }
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            if (volumeFlux == 0.0) {
                continue;
            }
            const auto& edge = graph.edges[edgeIndex];
            const std::uint32_t donorIndex = volumeFlux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t receiverIndex = volumeFlux > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double donorVolume = snapshot.mobileVolumesCubicMeters[donorIndex];
            if (!(donorVolume > 0.0)) {
                continue;
            }
            const double totalOutflow = snapshot.cellOutflowVolumesCubicMeters[donorIndex];
            const double outflowScale = totalOutflow > donorVolume ? (donorVolume / totalOutflow) : 1.0;
            const double transferredEnergy =
                (std::abs(volumeFlux) / donorVolume) * outflowScale * snapshot.skinEnergyAnomaliesJoules[donorIndex];
            snapshot.advectedSkinAnomaliesJoules[donorIndex] -= transferredEnergy;
            snapshot.advectedSkinAnomaliesJoules[receiverIndex] += transferredEnergy;
            snapshot.edgeTransferredSkinEnergiesJoules[edgeIndex] =
                volumeFlux > 0.0 ? transferredEnergy : -transferredEnergy;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double boundaryDelta = computeCellBoundarySkinEnergyDeltaJoules(
                graph, workspace, snapshot, cells, perTileAmbientSkinRatios, cellsPerTile, cellIndex);
            snapshot.advectedSkinAnomaliesJoules[cellIndex] += boundaryDelta;
            snapshot.cellBoundarySkinEnergyDeltasJoules[cellIndex] = boundaryDelta;
        }
        return;
    }

    const std::size_t cellChunkCount =
        (cellCount + parallelSkinAdvectionCellChunkSize - 1U) / parallelSkinAdvectionCellChunkSize;
    const std::size_t edgeChunkCount =
        (edgeCount + parallelSkinAdvectionEdgeChunkSize - 1U) / parallelSkinAdvectionEdgeChunkSize;

    // Pass 1: Parallel cell-gather of total outgoing volume flux in canonical CSR incidence order (1T == NT exact).
    const auto computeOutflowsChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * parallelSkinAdvectionCellChunkSize;
        const std::size_t endCell = std::min(beginCell + parallelSkinAdvectionCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double totalOutflow = 0.0;
            const std::uint32_t beginSlot = graph.cellEdgeOffsets[cellIndex];
            const std::uint32_t endSlot = graph.cellEdgeOffsets[cellIndex + 1U];
            for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                const double signedOutflow = static_cast<double>(graph.cellEdgeSigns[slot]) *
                                             workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[slot]];
                if (signedOutflow > 0.0) {
                    totalOutflow += signedOutflow;
                }
            }
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            if (boundaryVolume < 0.0) {
                totalOutflow += -boundaryVolume;
            }
            snapshot.cellOutflowVolumesCubicMeters[cellIndex] = totalOutflow;
        }
    };
    if (workQueue == nullptr || cellChunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            computeOutflowsChunk(chunkIndex);
        }
    } else {
        workQueue->runBatch(cellChunkCount, computeOutflowsChunk);
    }

    // Pass 2: Parallel per-edge transferred skin anomaly energy with zero scatter contention.
    const auto computeEdgeTransfersChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginEdge = chunkIndex * parallelSkinAdvectionEdgeChunkSize;
        const std::size_t endEdge = std::min(beginEdge + parallelSkinAdvectionEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
            const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            if (volumeFlux == 0.0) {
                snapshot.edgeTransferredSkinEnergiesJoules[edgeIndex] = 0.0;
                continue;
            }
            const auto& edge = graph.edges[edgeIndex];
            const std::uint32_t donorIndex = volumeFlux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const double donorVolume = snapshot.mobileVolumesCubicMeters[donorIndex];
            if (!(donorVolume > 0.0)) {
                snapshot.edgeTransferredSkinEnergiesJoules[edgeIndex] = 0.0;
                continue;
            }
            const double totalOutflow = snapshot.cellOutflowVolumesCubicMeters[donorIndex];
            const double outflowScale = totalOutflow > donorVolume ? (donorVolume / totalOutflow) : 1.0;
            const double transferredEnergy =
                (std::abs(volumeFlux) / donorVolume) * outflowScale * snapshot.skinEnergyAnomaliesJoules[donorIndex];
            snapshot.edgeTransferredSkinEnergiesJoules[edgeIndex] =
                volumeFlux > 0.0 ? transferredEnergy : -transferredEnergy;
        }
    };
    if (workQueue == nullptr || edgeChunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
            computeEdgeTransfersChunk(chunkIndex);
        }
    } else {
        workQueue->runBatch(edgeChunkCount, computeEdgeTransfersChunk);
    }

    // Pass 3: Parallel cell-gather of exact opposite-sign edge transfers plus outer boundary skin flux.
    const auto gatherAdvectedChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * parallelSkinAdvectionCellChunkSize;
        const std::size_t endCell = std::min(beginCell + parallelSkinAdvectionCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double anomaly = snapshot.skinEnergyAnomaliesJoules[cellIndex];
            const std::uint32_t beginSlot = graph.cellEdgeOffsets[cellIndex];
            const std::uint32_t endSlot = graph.cellEdgeOffsets[cellIndex + 1U];
            for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                anomaly -= static_cast<double>(graph.cellEdgeSigns[slot]) *
                           snapshot.edgeTransferredSkinEnergiesJoules[graph.cellEdgeIndices[slot]];
            }
            const double boundaryDelta = computeCellBoundarySkinEnergyDeltaJoules(
                graph, workspace, snapshot, cells, perTileAmbientSkinRatios, cellsPerTile, cellIndex);
            snapshot.cellBoundarySkinEnergyDeltasJoules[cellIndex] = boundaryDelta;
            snapshot.advectedSkinAnomaliesJoules[cellIndex] = anomaly + boundaryDelta;
        }
    };
    if (workQueue == nullptr || cellChunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            gatherAdvectedChunk(chunkIndex);
        }
    } else {
        workQueue->runBatch(cellChunkCount, gatherAdvectedChunk);
    }
}

double computePatchTotalTwoLayerThermalEnergyJoules(const LocalSurfaceFlowPatch& patch) noexcept {
    if (!patch.sharedGraph) {
        return 0.0;
    }
    const std::size_t cellCount = patch.state.cells.size();
    const bool hasSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == cellCount;
    world::CompensatedSum totalEnergySum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > patch.solverConfiguration.wettingThresholdMeters)) {
            continue;
        }
        const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
        const double totalMass = cell.densityKilogramsPerCubicMeter * cell.mobileDepthMeters * area;
        const double skinThickness = computeRadiativeSkinThicknessMetersInline(cell.mobileDepthMeters);
        const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
        const double bulkMass = std::max(0.0, totalMass - skinMass);
        const double skinTemperature =
            hasSkinTemperatures ? patch.cellSkinTemperaturesKelvin[cellIndex] : cell.temperatureKelvin;
        const double cellEnergy = bulkMass * computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin) +
                                  skinMass * computeCellSpecificInternalEnergyInline(cell, skinTemperature);
        world::accumulate(totalEnergySum, cellEnergy);
    }
    return world::combined(totalEnergySum);
}

} // namespace derivean::engine::surfaceFlowPatch
