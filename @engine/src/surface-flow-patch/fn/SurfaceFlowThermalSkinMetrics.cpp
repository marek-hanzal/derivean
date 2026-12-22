#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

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

double computeMeanWetTileSkinTemperatureRatio(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> cells,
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
