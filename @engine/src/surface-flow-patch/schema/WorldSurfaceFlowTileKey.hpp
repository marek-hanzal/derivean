#pragma once

#include <compare>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Camera-independent world-space identifier for a persistent surface-flow tile quantized on a cube-sphere face.
struct WorldSurfaceFlowTileKey {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint8_t cubeFaceIndex = 0U;
    std::int64_t tileHorizontalIndex = 0;
    std::int64_t tileVerticalIndex = 0;

    [[nodiscard]] bool operator==(const WorldSurfaceFlowTileKey&) const noexcept = default;
    [[nodiscard]] auto operator<=>(const WorldSurfaceFlowTileKey&) const noexcept = default;
};

} // namespace derivean::engine::surfaceFlowPatch
