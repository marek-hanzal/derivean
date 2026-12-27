#pragma once

#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline bool isValidActiveSurfaceFlowPatch(const LocalSurfaceFlowPatch* patch) noexcept {
    return patch != nullptr && patch->hasActiveMobileFlow && patch->sharedGraph &&
           patch->state.cells.size() == patch->cellDirectionsUnit.size() &&
           patch->sharedGraph->cellAreasSquareMeters.size() == patch->state.cells.size() &&
           patch->planetRadiusMeters > 0.0;
}

[[nodiscard]] inline bool isValidMeltReceivableSurfaceFlowPatch(const LocalSurfaceFlowPatch* patch) noexcept {
    return patch != nullptr && patch->sharedGraph && patch->state.cells.size() == patch->cellDirectionsUnit.size() &&
           patch->sharedGraph->cellAreasSquareMeters.size() == patch->state.cells.size() &&
           patch->planetRadiusMeters > 0.0;
}

[[nodiscard]] inline std::vector<LocalSurfaceFlowPatch*> collectUniqueActiveSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches) {
    std::vector<LocalSurfaceFlowPatch*> uniquePatches;
    uniquePatches.reserve(patches.size());
    for (LocalSurfaceFlowPatch* patch : patches) {
        if (!isValidActiveSurfaceFlowPatch(patch)) {
            continue;
        }
        if (std::ranges::find(uniquePatches, patch) == uniquePatches.end()) {
            uniquePatches.push_back(patch);
        }
    }
    return uniquePatches;
}

[[nodiscard]] inline std::vector<LocalSurfaceFlowPatch*> collectUniqueMeltReceivableSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches) {
    std::vector<LocalSurfaceFlowPatch*> uniquePatches;
    uniquePatches.reserve(patches.size());
    for (LocalSurfaceFlowPatch* patch : patches) {
        if (!isValidMeltReceivableSurfaceFlowPatch(patch)) {
            continue;
        }
        if (std::ranges::find(uniquePatches, patch) == uniquePatches.end()) {
            uniquePatches.push_back(patch);
        }
    }
    return uniquePatches;
}

[[nodiscard]] inline double computeSurfaceFlowCellMassKilograms(const LocalSurfaceFlowPatch& patch,
                                                                std::size_t cellIndex) noexcept {
    const auto& cell = patch.state.cells[cellIndex];
    const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
    const double density = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
    return std::max(cell.mobileDepthMeters, 0.0) * area * density;
}

[[nodiscard]] inline double computeSurfaceFlowCellEnthalpyJoules(const LocalSurfaceFlowPatch& patch,
                                                                 std::size_t cellIndex) noexcept {
    const auto& cell = patch.state.cells[cellIndex];
    const double massKilograms = computeSurfaceFlowCellMassKilograms(patch, cellIndex);
    return massKilograms * computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
}

[[nodiscard]] inline double resolveWaterPatchCellSkinTemperatureKelvin(
    const LocalSurfaceFlowPatch& patch, std::size_t cellIndex,
    const simulation::surfaceFlow::SurfaceFlowCellState& cell) noexcept {
    const double initialSkin = cellIndex < patch.cellInitialSkinTemperaturesKelvin.size()
                                   ? static_cast<double>(patch.cellInitialSkinTemperaturesKelvin[cellIndex])
                                   : cell.temperatureKelvin;
    const double initialBulk = cellIndex < patch.cellInitialBulkTemperaturesKelvin.size()
                                   ? static_cast<double>(patch.cellInitialBulkTemperaturesKelvin[cellIndex])
                                   : 0.0;
    return evaluateWaterFlowCellSkinTemperatureKelvin(cell.mobileDepthMeters, initialSkin, initialBulk,
                                                      cell.temperatureKelvin);
}

// Conservatively deposits (addedVolume, addedMass, addedEnthalpy) into one surface-flow cell while preserving exact
// total volume, total mass, and total internal enthalpy via piecewise-linear latent-heat temperature recovery.
inline void depositConservedFluidMassAndEnthalpyIntoCell(LocalSurfaceFlowPatch& patch, std::size_t cellIndex,
                                                         double addedVolumeCubicMeters, double addedMassKilograms,
                                                         double addedEnthalpyJoules) noexcept {
    auto& cell = patch.state.cells[cellIndex];
    const double cellArea = std::max(patch.sharedGraph->cellAreasSquareMeters[cellIndex], 1.0e-9);
    const double previousDepth = std::max(cell.mobileDepthMeters, 0.0);
    const double previousVolume = previousDepth * cellArea;
    const double previousDensity = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
    const double previousMass = previousVolume * previousDensity;
    const double previousEnthalpy =
        previousMass * computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);

    const double updatedVolume = previousVolume + std::max(addedVolumeCubicMeters, 0.0);
    const double updatedMass = previousMass + std::max(addedMassKilograms, 0.0);
    const double updatedEnthalpy = std::max(0.0, previousEnthalpy + addedEnthalpyJoules);
    if (!(updatedVolume > 0.0) || !(updatedMass > 0.0)) {
        return;
    }

    cell.mobileDepthMeters = updatedVolume / cellArea;
    cell.densityKilogramsPerCubicMeter = updatedMass / updatedVolume;
    const double specificInternalEnergy = updatedEnthalpy / updatedMass;
    recoverCellTemperatureAndLiquidFractionInline(cell, specificInternalEnergy, cell.temperatureKelvin,
                                                  cell.liquidMassFraction);
    if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
        patch.cellSkinTemperaturesKelvin[cellIndex] =
            patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                ? resolveWaterPatchCellSkinTemperatureKelvin(patch, cellIndex, cell)
                : std::max(patch.cellSkinTemperaturesKelvin[cellIndex], cell.temperatureKelvin);
    }
}

inline void writeOptionalFluidConservationOutputs(double netVolumeChangeCubicMeters, double netMassChangeKilograms,
                                                  double netEnthalpyChangeJoules, double* netVolumeChangeCubicMetersOut,
                                                  double* netMassChangeKilogramsOut,
                                                  double* netEnthalpyChangeJoulesOut) noexcept {
    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = netVolumeChangeCubicMeters;
    }
    if (netMassChangeKilogramsOut != nullptr) {
        *netMassChangeKilogramsOut = netMassChangeKilograms;
    }
    if (netEnthalpyChangeJoulesOut != nullptr) {
        *netEnthalpyChangeJoulesOut = netEnthalpyChangeJoules;
    }
}

} // namespace derivean::engine::surfaceFlowPatch
