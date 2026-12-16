#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

// Applies continuous, discretely power-conserving Stefan-Boltzmann thermal localization for active
// subsurface-to-surface fluid heat flux (surfaceFluidHeatFluxWattsPerSquareMeter > 0) along each cell's
// permeability-weighted strike conduit. Strictly thermal-only (never alters elevationMeters or
// emplacedFluidThicknessMeters), continuous down to 0.0 W/m^2, material-agnostic (reads multi-species EOS emissivity
// and solidus directly), and zero-cost when heat flux is zero.
void applyActiveFluidConduitLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         std::span<const float> cellSpacingMetersU,
                                         std::span<const float> cellSpacingMetersV,
                                         std::span<const float> principalAxisU, std::span<const float> principalAxisV,
                                         RegionalCrustTile& tileInOut);

} // namespace derivean::engine::regionalCrustCascade
