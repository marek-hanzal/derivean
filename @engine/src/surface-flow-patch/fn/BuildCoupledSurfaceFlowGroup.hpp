#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

struct CoupledSurfaceFlowSeamBinding {
    WorldSurfaceFlowSeamKey seamKey{};
    std::size_t edgeOffset = 0U;
    std::size_t edgeCount = 0U;
};

struct CoupledSurfaceFlowGroupLayout {
    std::uint32_t gridSideCells = 0U;
    std::size_t cellsPerTile = 0U;
    std::size_t internalEdgesPerTile = 0U;
    std::vector<CoupledSurfaceFlowSeamBinding> seamBindings;
};

// Computes canonical quadratic open-boundary relaxation rate [1/s] from rim distance.
[[nodiscard]] double computeOpenBoundaryRelaxationRate(std::uint32_t rimDistance, bool isOpenBoundaryCell) noexcept;

// Assembles a single conservative SurfaceFlowGraph and SurfaceFlowState over a sorted group of
// non-overlapping canonical tiles, joining shared cardinal seams with real finite-volume edges and
// removing open-boundary damping along coupled internal seams.
[[nodiscard]] std::expected<CoupledSurfaceFlowGroupLayout, std::string> assembleCoupledSurfaceFlowGroup(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles);

} // namespace derivean::engine::surfaceFlowPatch
