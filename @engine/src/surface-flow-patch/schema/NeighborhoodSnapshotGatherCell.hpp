#pragma once

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Precomputed invariant bilinear gather tap for one cell of a published 128 x 128 neighborhood snapshot.
// Eliminates per-tick spherical normalization, cube-face quantization, and gnomonic projection across 16,384 cells.
struct NeighborhoodSnapshotGatherCell {
    std::uint16_t ownerSlotIndex = 0U;
    std::uint16_t northWestCellIndex = 0U;
    std::uint16_t northEastCellIndex = 0U;
    std::uint16_t southWestCellIndex = 0U;
    std::uint16_t southEastCellIndex = 0U;
    std::uint8_t singleTap = 0U;
    std::uint8_t validOwnerProjection = 0U;
    double weightEast = 0.0;
    double weightSouth = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch
