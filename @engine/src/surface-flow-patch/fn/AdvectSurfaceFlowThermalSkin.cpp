#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

using namespace simulation::surfaceFlow;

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
            const double skinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
            const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
            const double bulkSpecificEnergy =
                computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
            const double skinSpecificEnergy =
                computeCellSpecificInternalEnergyJoulesPerKilogram(cell, patch.cellSkinTemperaturesKelvin[cellIndex]);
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
                                             std::span<const double> perTileAmbientSkinRatios,
                                             std::size_t cellsPerTile) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph.edges.size();
    snapshot.cellOutflowVolumesCubicMeters.assign(cellCount, 0.0);
    snapshot.advectedSkinAnomaliesJoules = snapshot.skinEnergyAnomaliesJoules;
    snapshot.edgeTransferredSkinEnergiesJoules.assign(edgeCount, 0.0);
    snapshot.cellBoundarySkinEnergyDeltasJoules.assign(cellCount, 0.0);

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
        const double transferFraction = (std::abs(volumeFlux) / donorVolume) * outflowScale;
        const double transferredEnergy = transferFraction * snapshot.skinEnergyAnomaliesJoules[donorIndex];
        snapshot.advectedSkinAnomaliesJoules[donorIndex] -= transferredEnergy;
        snapshot.advectedSkinAnomaliesJoules[receiverIndex] += transferredEnergy;
        snapshot.edgeTransferredSkinEnergiesJoules[edgeIndex] =
            volumeFlux > 0.0 ? transferredEnergy : -transferredEnergy;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
        const double preVolume = snapshot.mobileVolumesCubicMeters[cellIndex];
        if (boundaryVolume == 0.0 || !(preVolume > 0.0)) {
            continue;
        }
        if (boundaryVolume < 0.0) {
            const double totalOutflow = snapshot.cellOutflowVolumesCubicMeters[cellIndex];
            const double outflowScale = totalOutflow > preVolume ? (preVolume / totalOutflow) : 1.0;
            const double outflowFraction = (-boundaryVolume / preVolume) * outflowScale;
            const double boundaryDeltaJoules = -outflowFraction * snapshot.skinEnergyAnomaliesJoules[cellIndex];
            snapshot.advectedSkinAnomaliesJoules[cellIndex] += boundaryDeltaJoules;
            snapshot.cellBoundarySkinEnergyDeltasJoules[cellIndex] = boundaryDeltaJoules;
        } else {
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
                        const double skinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
                        const double skinMass =
                            cell.densityKilogramsPerCubicMeter * skinThickness * graph.cellAreasSquareMeters[cellIndex];
                        const double bulkSpecificEnergy =
                            computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                        const double incomingSkinSpecificEnergy =
                            computeCellSpecificInternalEnergyJoulesPerKilogram(cell, incomingSkinTemperature);
                        incomingAnomalyJoules = skinMass * (incomingSkinSpecificEnergy - bulkSpecificEnergy);
                    }
                }
            }
            const double boundaryDeltaJoules = inflowFraction * incomingAnomalyJoules;
            snapshot.advectedSkinAnomaliesJoules[cellIndex] += boundaryDeltaJoules;
            snapshot.cellBoundarySkinEnergyDeltasJoules[cellIndex] = boundaryDeltaJoules;
        }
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
        const double skinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
        const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
        const double bulkMass = std::max(0.0, totalMass - skinMass);
        const double skinTemperature =
            hasSkinTemperatures ? patch.cellSkinTemperaturesKelvin[cellIndex] : cell.temperatureKelvin;
        const double cellEnergy =
            bulkMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin) +
            skinMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, skinTemperature);
        world::accumulate(totalEnergySum, cellEnergy);
    }
    return world::combined(totalEnergySum);
}

} // namespace derivean::engine::surfaceFlowPatch
