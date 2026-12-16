#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::engine::surfaceFlowPatch {

// Builds a finite-volume SurfaceFlowGraph matching the exact spherical-quad areas, shared border edge lengths,
// and center-to-center chord distances of a canonical non-overlapping cube-sphere world tile.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowGraph, std::string> buildWorldSurfaceFlowTileGraph(
    const WorldSurfaceFlowTileKey& tileKey, std::uint32_t gridSideCells, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters);

} // namespace derivean::engine::surfaceFlowPatch
