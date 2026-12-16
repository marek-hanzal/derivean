#pragma once

#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <compare>

namespace derivean::engine::surfaceFlowPatch {

// Canonical ordered identifier for the shared border seam between two cardinal neighboring world flow tiles.
// Always stores the lower-index tile first (west before east, or north before south on the same cube face).
struct WorldSurfaceFlowSeamKey {
    WorldSurfaceFlowTileKey firstTileKey{};
    WorldSurfaceFlowTileKey secondTileKey{};

    [[nodiscard]] bool operator==(const WorldSurfaceFlowSeamKey&) const noexcept = default;
    [[nodiscard]] auto operator<=>(const WorldSurfaceFlowSeamKey&) const noexcept = default;
};

} // namespace derivean::engine::surfaceFlowPatch
