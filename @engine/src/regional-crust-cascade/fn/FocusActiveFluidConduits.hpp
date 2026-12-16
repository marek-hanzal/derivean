#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

// Applies exact Stefan-Boltzmann radiating-area conservation for active subsurface-to-surface fluid heat flux
// (surfaceFluidHeatFluxWattsPerSquareMeter > 0) and conservative local fluid focusing along the cell's tectonic strike
// conduit. Material-agnostic (reads EOS solidus, melting band, and emissivity directly) and strictly zero-cost when
// all touched cells have zero fluid heat flux.
void applyActiveFluidConduitLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         std::span<const float> cellSpacingMetersU,
                                         std::span<const float> cellSpacingMetersV,
                                         std::span<const float> principalAxisU, std::span<const float> principalAxisV,
                                         RegionalCrustTile& tileInOut, bool focusFluidTopography);

} // namespace derivean::engine::regionalCrustCascade
