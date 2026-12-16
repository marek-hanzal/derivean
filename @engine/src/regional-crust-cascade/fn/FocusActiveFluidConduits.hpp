#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

// Applies continuous, discretely power-conserving Stefan-Boltzmann conduit localization for active
// subsurface-to-surface fluid heat flux (surfaceFluidHeatFluxWattsPerSquareMeter > 0) onto real topographic depressions
// (crater bowls, valleys, fault troughs) and brittle fracture basins, with exact volume-conserving hydrostatic pool
// leveling (net volume change = 0), authoritative mobile liquid depth, and dark quenched basaltic shoreline banks.
// Material-agnostic (reads multi-species EOS emissivity, solidus, and liquidus directly), continuous as heat flux
// approaches 0.0 W/m^2, seamless across Stage A / Stage B tile boundaries, and zero-cost when heat flux is zero.
void applyActiveFluidConduitLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         std::span<const float> cellSpacingMetersU,
                                         std::span<const float> cellSpacingMetersV,
                                         std::span<const float> principalAxisU, std::span<const float> principalAxisV,
                                         RegionalCrustTile& tileInOut,
                                         const RegionalCrustTile* parentStageATile = nullptr);

} // namespace derivean::engine::regionalCrustCascade
