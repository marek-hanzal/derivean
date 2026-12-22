#pragma once

#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Jointly injects a single world-space Ward & Asphaug (2000) radial cavity/rim displacement anchored strictly to
// impactEvent.forecast.impactDirectionUnit across all participating resident surface-flow tiles, carrying exact
// donor volume, mass, and enthalpy atomically across tile boundaries plus bounded shock thermal energy and outward
// radial wave momentum impulse.
[[nodiscard]] bool injectBolideSplashWaveAcrossSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches, const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
    double* netVolumeChangeCubicMetersOut = nullptr, double* netMassChangeKilogramsOut = nullptr,
    double* netEnthalpyChangeJoulesOut = nullptr, double* depositedShockThermalEnergyJoulesOut = nullptr) noexcept;

[[nodiscard]] bool injectBolideSplashWaveIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
    double* netVolumeChangeCubicMetersOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
