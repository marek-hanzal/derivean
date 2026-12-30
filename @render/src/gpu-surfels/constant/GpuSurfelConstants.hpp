#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::gpuSurfels {

// Persistent brick-coupled 3D Surfel pool constants (51,200 Band A bricks x 64 surfels x 24 B = 75.00 MiB VRAM).
inline constexpr std::uint32_t gpuSurfelSlotsPerBrick = 64U;
inline constexpr std::uint32_t gpuSurfelPoolCapacity =
    sparseSdf::sparseSdfTotalBrickSlotCapacity * gpuSurfelSlotsPerBrick;
inline constexpr std::uint32_t gpuSurfelMaximumSmallVisibleCount = 1'048'576U;
inline constexpr std::uint32_t gpuSurfelTileSizePixels = 16U;
inline constexpr std::uint32_t gpuSurfelMaximumEntriesPerTile = 256U;
inline constexpr std::uint32_t gpuSurfelMaximumSupportedTileCount = 58'000U;
inline constexpr std::uint32_t gpuSurfelIndirectAndCounterWordCount = 16U;

inline constexpr std::uint32_t gpuSurfelShapeProfileCushion = 0U;
inline constexpr std::uint32_t gpuSurfelShapeProfileFoliageTuft = 1U;
inline constexpr std::uint32_t gpuSurfelShapeProfileGranularClast = 2U;
inline constexpr std::uint32_t gpuSurfelShapeProfileSurfaceMat = 3U;

inline constexpr float gpuSurfelMaximumRenderDistanceMeters = 135.0f;
inline constexpr float gpuSurfelSmallDiameterThresholdPixels = 5.5f;

inline constexpr std::size_t gpuSurfelMaximumAllowedGpuBytes = 128ULL * 1024ULL * 1024ULL;

static_assert(gpuSurfelPoolCapacity == 3'276'800U);

} // namespace derivean::render::gpuSurfels
