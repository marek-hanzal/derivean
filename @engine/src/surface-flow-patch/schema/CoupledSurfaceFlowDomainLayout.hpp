#pragma once

#include "surface-flow-patch/schema/WorldSurfaceFlowSeamDescriptor.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Binding of one shared inter-tile seam into the concatenated coupled domain SurfaceFlowGraph edge vector.
struct CoupledSurfaceFlowSeamBinding {
    WorldSurfaceFlowSeamDescriptor descriptor{};
    std::size_t firstTileIndex = 0U;
    std::size_t secondTileIndex = 0U;
    std::size_t edgeOffset = 0U;
    std::size_t edgeCount = 0U;
};

// Deterministic topological layout mapping a sorted canonical coupled tile domain onto one finite-volume graph.
struct CoupledSurfaceFlowDomainLayout {
    std::uint32_t gridSideCells = 0U;
    std::size_t cellsPerTile = 0U;
    std::size_t internalEdgesPerTile = 0U;
    std::vector<WorldSurfaceFlowTileKey> tileKeys;
    std::vector<std::uint8_t> tileImpermeableBorderMasks;
    std::vector<std::uint8_t> tileCoupledBorderMasks;
    std::vector<std::uint8_t> cellOpenSidesMasks;
    std::vector<double> cellOpenFaceLengthsMeters;
    std::vector<CoupledSurfaceFlowSeamBinding> seamBindings;
};

} // namespace derivean::engine::surfaceFlowPatch
