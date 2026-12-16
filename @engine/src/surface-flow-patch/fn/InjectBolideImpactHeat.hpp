#pragma once

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

// Cleanly injects shock thermal energy from a live bolide impact into mobile fluid cells inside an active
// LocalSurfaceFlowPatch when the crater footprint overlaps the patch, strictly conserving cell fluid mass
// (zero change to mobileDepthMeters or accretedBedThicknessMeters).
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

    bool anyCellHeated = false;
    const std::size_t cellCount = patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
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
        const double targetTemperatureKelvin =
            cell.temperatureKelvin +
            thermalWeight * std::max(0.0, craterEdit.peakShockFloorTemperatureKelvin - cell.temperatureKelvin);
        if (targetTemperatureKelvin > cell.temperatureKelvin) {
            cell.temperatureKelvin = targetTemperatureKelvin;
            if (cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin) {
                cell.liquidMassFraction =
                    std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) /
                                   (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin),
                               0.0, 1.0);
            }
            if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
                patch.cellSkinTemperaturesKelvin[cellIndex] =
                    std::max(patch.cellSkinTemperaturesKelvin[cellIndex], targetTemperatureKelvin);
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
