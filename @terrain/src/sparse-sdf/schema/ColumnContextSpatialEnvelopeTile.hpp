#pragma once

#include <array>
#include <cstddef>

namespace derivean::terrain::sparseSdf {

// Planar 8x8 spatial envelope tile stored in 2D Morton (Z-order) macro-tile layout per 128x128 clipmap ring (16x16 =
// 256 tiles/ring, 1.83 MiB across all 9 rings vs 28.31 MiB row-major cpuCells).
// Each planar 64-float channel occupies 256 bytes (2 Apple Silicon / 4 x86 cache lines) with stride-1 contiguous X rows
// for SIMD footprint scans and 64 KiB/ring L1-resident elevation access during slope refinement, paired with exact
// per-tile elevation/margin bounds for O(1) interior tile reduction.
struct alignas(64) ColumnContextSpatialEnvelopeTile {
    std::array<float, 64U> surfaceElevationsMeters{};
    std::array<float, 64U> upwardMarginsMeters{};
    std::array<float, 64U> downwardMarginsMeters{};
    float tileMinimumElevationMeters = 0.0f;
    float tileMaximumElevationMeters = 0.0f;
    float tileMaximumUpwardMarginMeters = 2.0f;
    float tileMaximumDownwardMarginMeters = 2.0f;
};

static_assert(alignof(ColumnContextSpatialEnvelopeTile) == 64U);

} // namespace derivean::terrain::sparseSdf
