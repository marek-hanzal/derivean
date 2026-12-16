#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Extracts authoritative physical properties of a Voronoi surface column strictly from planetSnapshot
// (fields, material, mechanics, tectonicSurface), including layer K-2 substrate temperature, conductance,
// equation-of-state thermal expansivity, and authoritative global column tangent velocity.
// Returns valid = false when required gravity or thermodynamic data are missing or invalid (zero 9.81 fallback).
[[nodiscard]] AuthoritativeFlowColumnData readAuthoritativeFlowColumnData(const planetRun::Snapshot& planetSnapshot,
                                                                          std::uint32_t columnIndex) noexcept;

// Collects every Voronoi column overlapping the patch's bounding cap plus corner and center Delaunay triangles
// so no localized molten spot inside the patch footprint can ever be missed.
void collectOverlappingPatchColumns(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                    const LocalSurfaceFlowPatch& patch, std::vector<std::uint32_t>& uniqueColumnsOut);

} // namespace derivean::engine::surfaceFlowPatch
