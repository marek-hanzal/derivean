#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

// Spatial configuration of the 4 two-way coupled 512 x 512 GPU compute surface domains.
// Exact 8:1 power-of-two nesting (inner 64 x 64 cells of domain D+1 == full 512 x 512 of domain D).
inline constexpr std::uint32_t gpuSurfaceDomainCount = 4U;
inline constexpr std::uint32_t gpuSurfaceDomainDimension = 512U;
inline constexpr std::uint32_t gpuSurfaceCellsPerDomain = gpuSurfaceDomainDimension * gpuSurfaceDomainDimension;
inline constexpr std::uint32_t gpuSurfaceTotalCellCount = gpuSurfaceDomainCount * gpuSurfaceCellsPerDomain;

// Cell spacing [m]: 0.125 m (64 m span), 1.0 m (512 m span), 8.0 m (4.096 km span), 64.0 m (32.768 km span).
inline constexpr std::array<float, gpuSurfaceDomainCount> gpuSurfaceDomainSpacingMeters = {
    0.125f, 1.0f, 8.0f, 64.0f
};

// Effective Airy deep-fluid gravity wave depth [m] matching each domain's dominant wave regime (Airy 1845).
// All 4 domains share a unified physical surface elevation anomaly eta = depth - referenceDepth.
inline constexpr std::array<float, gpuSurfaceDomainCount> gpuSurfaceDomainReferenceDepthMeters = {
    4.0f, 16.0f, 64.0f, 256.0f
};

} // namespace derivean::engine::gpu
