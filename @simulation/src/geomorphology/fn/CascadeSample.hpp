#pragma once

#include "geometry/type/Vec3.hpp"
#include "geomorphology/type/CascadeTile.hpp"

namespace derivean::geomorphology {

// Continuous 3D ECEF query into a compiled cubed-sphere `CascadeTile` (interior + apron).
// Projects `unitDir` onto `tile.key.face` so apron queries across cube-face edges and corners
// stay continuous without sibling tile lookups.
CascadeSurfaceSample sampleCascadeTile(const CascadeTile& tile, geometry::Vec3 unitDir) noexcept;

// Measures exact area-weighted integrals over the interior nodes of `tile`.
CascadeConservationBudget measureCascadeBudget(const CascadeTile& tile) noexcept;

// Computes the maximum relative conservation error across elevation, bedrock, sediment, water,
// ice, river discharge, and all 4 lithology channels against `tile.parentBudget`.
double cascadeConservationError(const CascadeTile& tile) noexcept;

} // namespace derivean::geomorphology
