#pragma once

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Cleanly injects shock thermal energy from a live bolide impact into mobile fluid cells inside an active
// LocalSurfaceFlowPatch when the crater footprint overlaps the patch, strictly conserving cell fluid mass
// (zero change to mobileDepthMeters or accretedBedThicknessMeters) and bounding total injected enthalpy
// strictly <= craterEdit.shockThermalEnergyJoules.
[[nodiscard]] inline bool injectBolideImpactHeatIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::PersistentBolideCraterEdit& craterEdit) noexcept {
    if (!patch.hasActiveMobileFlow || patch.state.cells.size() != patch.cellDirectionsUnit.size() ||
        !(craterEdit.outerBoundingRadiusMeters > 0.0) || !(craterEdit.planetRadiusMeters > 0.0)) {
        return false;
    }

    const auto& geometry = craterEdit.preparedGeometry;
    const double patchHalfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    const core::Vector3Double patchCenterCore{patch.centerDirectionUnit.x, patch.centerDirectionUnit.y,
                                              patch.centerDirectionUnit.z};
    const double centerSeparationDot =
        std::clamp(core::computeDotProduct(patchCenterCore, geometry.centerDirection), -1.0, 1.0);
    const double centerSeparationMeters = patch.planetRadiusMeters * std::acos(centerSeparationDot);
    if (centerSeparationMeters > patchHalfExtentMeters * 1.45 + craterEdit.outerBoundingRadiusMeters) {
        return false;
    }

    struct PendingCellHeatInjection {
        std::size_t cellIndex = 0U;
        double cellMassKilograms = 0.0;
        double currentSpecificEnergyJoulesPerKilogram = 0.0;
        double demandedEnergyJoules = 0.0;
    };

    const bool hasGraphAreas =
        patch.sharedGraph && patch.sharedGraph->cellAreasSquareMeters.size() == patch.state.cells.size();
    const double fallbackCellAreaSquareMeters = patch.cellSpacingMeters * patch.cellSpacingMeters;
    std::vector<PendingCellHeatInjection> pendingCells;
    double totalDemandedEnergyJoules = 0.0;

    const std::size_t cellCount = patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > 1.0e-6)) {
            continue;
        }
        const glm::dvec3 direction = patch.cellDirectionsUnit[cellIndex];
        const core::Vector3Double directionCore{direction.x, direction.y, direction.z};
        const double normalDot = core::computeDotProduct(directionCore, geometry.centerDirection);
        if (normalDot < craterEdit.minimumNormalDot) {
            continue;
        }
        const double radialDistanceMeters = patch.planetRadiusMeters * std::acos(std::clamp(normalDot, -1.0, 1.0));
        const double normalizedRadius = radialDistanceMeters / std::max(geometry.rimRadiusMeters, 1.0);
        if (normalizedRadius >= 1.12) {
            continue;
        }
        const double thermalWeight =
            1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.40, 1.12, normalizedRadius);
        // Cap liquid ocean shock heating at the credited 1-bar boiling point (373.15 K, Wagner & Pruss 2002) so
        // nearby dry-shoreline impacts never overheat coastal water into incandescent blackbody glow.
        const double maximumFluidTemperatureKelvin =
            patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                ? std::max(cell.temperatureKelvin,
                           simulation::thermodynamics::waterEquationOfState.volatileCondensationTemperatureKelvin)
                : craterEdit.peakShockFloorTemperatureKelvin;
        const double targetTemperatureKelvin =
            std::min(maximumFluidTemperatureKelvin,
                     cell.temperatureKelvin + thermalWeight * std::max(0.0, craterEdit.peakShockFloorTemperatureKelvin -
                                                                                cell.temperatureKelvin));
        if (!(targetTemperatureKelvin > cell.temperatureKelvin)) {
            continue;
        }
        const double cellArea =
            hasGraphAreas ? patch.sharedGraph->cellAreasSquareMeters[cellIndex] : fallbackCellAreaSquareMeters;
        const double cellMassKilograms =
            std::max(cell.densityKilogramsPerCubicMeter, 1.0) * cell.mobileDepthMeters * cellArea;
        const double currentSpecificEnergy =
            simulation::surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        const double targetSpecificEnergy =
            simulation::surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogram(cell, targetTemperatureKelvin);
        const double demandedEnergyJoules =
            cellMassKilograms * std::max(0.0, targetSpecificEnergy - currentSpecificEnergy);
        if (demandedEnergyJoules > 0.0) {
            pendingCells.push_back(PendingCellHeatInjection{
                .cellIndex = cellIndex,
                .cellMassKilograms = cellMassKilograms,
                .currentSpecificEnergyJoulesPerKilogram = currentSpecificEnergy,
                .demandedEnergyJoules = demandedEnergyJoules,
            });
            totalDemandedEnergyJoules += demandedEnergyJoules;
        }
    }

    if (pendingCells.empty() || !(totalDemandedEnergyJoules > 0.0)) {
        return false;
    }

    // Strictly cap total injected thermal enthalpy by craterEdit.shockThermalEnergyJoules (when provided > 0).
    const double energyBudgetScale =
        (craterEdit.shockThermalEnergyJoules > 0.0 && totalDemandedEnergyJoules > craterEdit.shockThermalEnergyJoules)
            ? (craterEdit.shockThermalEnergyJoules / totalDemandedEnergyJoules)
            : 1.0;

    bool anyCellHeated = false;
    for (const auto& entry : pendingCells) {
        auto& cell = patch.state.cells[entry.cellIndex];
        const double nextSpecificEnergy =
            entry.currentSpecificEnergyJoulesPerKilogram +
            (entry.demandedEnergyJoules * energyBudgetScale) / std::max(entry.cellMassKilograms, 1.0e-6);
        double nextTemperatureKelvin = cell.temperatureKelvin;
        double nextLiquidMassFraction = cell.liquidMassFraction;
        simulation::surfaceFlow::recoverCellTemperatureAndLiquidFraction(cell, nextSpecificEnergy,
                                                                         nextTemperatureKelvin, nextLiquidMassFraction);
        if (nextTemperatureKelvin > cell.temperatureKelvin) {
            cell.temperatureKelvin = nextTemperatureKelvin;
            cell.liquidMassFraction = nextLiquidMassFraction;
            if (entry.cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
                patch.cellSkinTemperaturesKelvin[entry.cellIndex] =
                    patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                        ? resolveWaterPatchCellSkinTemperatureKelvin(patch, entry.cellIndex, cell)
                        : std::max(patch.cellSkinTemperaturesKelvin[entry.cellIndex], nextTemperatureKelvin);
            }
            anyCellHeated = true;
        }
    }

    if (anyCellHeated) {
        patch.hasExternalPhysicalInput = true;
    }
    return anyCellHeated;
}

} // namespace derivean::engine::surfaceFlowPatch
