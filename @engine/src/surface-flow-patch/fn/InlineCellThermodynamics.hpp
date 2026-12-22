#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline double computeRadiativeSkinThicknessMetersInline(double mobileDepthMeters) noexcept {
    if (!std::isfinite(mobileDepthMeters) || !(mobileDepthMeters > 0.0)) {
        return 0.0;
    }
    return std::min(defaultRadiativeSurfaceSkinThicknessMeters, 0.5 * mobileDepthMeters);
}

// Re-export canonical simulation inline thermodynamics directly (avoids ADL ambiguity with simulation::surfaceFlow).
using simulation::surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline;
using simulation::surfaceFlow::evaluateCellLiquidFractionInline;
using simulation::surfaceFlow::recoverCellTemperatureAndLiquidFractionInline;

[[nodiscard]] inline double computeCellSpecificInternalEnergyInline(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double temperatureKelvin) noexcept {
    return simulation::surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, temperatureKelvin);
}

} // namespace derivean::engine::surfaceFlowPatch
