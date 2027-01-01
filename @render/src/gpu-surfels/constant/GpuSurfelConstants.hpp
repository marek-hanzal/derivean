#pragma once

#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "gpu-surfels/schema/GpuSurfelBrickSummary.hpp"
#include "gpu-surfels/schema/GpuSurfelRecord.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::gpuSurfels {

// Persistent brick-coupled 3D Surfel pool constants (51,200 Band A bricks x 64 surfels x 16 B = 50.00 MiB VRAM).
inline constexpr std::uint32_t gpuSurfelSlotsPerBrick = 64U;
inline constexpr std::uint32_t gpuSurfelPoolCapacity =
    terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity * gpuSurfelSlotsPerBrick;
inline constexpr std::uint32_t gpuSurfelMaximumSmallVisibleCount = 262'144U;
inline constexpr std::uint32_t gpuSurfelTileSizePixels = 16U;
inline constexpr std::uint32_t gpuSurfelMaximumEntriesPerTile = 128U;
inline constexpr std::uint32_t gpuSurfelMaximumSupportedTileCount = 58'000U;
inline constexpr std::uint32_t gpuSurfelIndirectAndCounterWordCount = 16U;
inline constexpr std::size_t gpuSurfelBrickSlotOriginByteSize = 16ULL;

inline constexpr std::uint32_t gpuSurfelShapeProfileCushion = 0U;
inline constexpr std::uint32_t gpuSurfelShapeProfileFoliageTuft = 1U;
inline constexpr std::uint32_t gpuSurfelShapeProfileGranularClast = 2U;
inline constexpr std::uint32_t gpuSurfelShapeProfileSurfaceMat = 3U;

// Cap outer surfel distance inside the unmorphed Band A [0..120 m] SDF carving zone (before [125..148 m] morph).
inline constexpr float gpuSurfelMaximumRenderDistanceMeters = 120.0f;
inline constexpr float gpuSurfelSmallDiameterThresholdPixels = 5.5f;

inline constexpr std::size_t gpuSurfelMaximumAllowedGpuBytes = 128ULL * 1024ULL * 1024ULL;
inline constexpr std::size_t gpuSurfelFallbackHiZTextureBytes = 4ULL;
inline constexpr std::size_t gpuSurfelFixedPoolGpuBytes =
    static_cast<std::size_t>(gpuSurfelPoolCapacity) * sizeof(GpuSurfelRecord) +
    static_cast<std::size_t>(terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity) * gpuSurfelBrickSlotOriginByteSize +
    static_cast<std::size_t>(terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity) * sizeof(GpuSurfelBrickMetadata) +
    static_cast<std::size_t>(terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity) * sizeof(GpuSurfelBrickSummary) +
    static_cast<std::size_t>(terrain::sparseSdf::sparseSdfMaximumBakeJobsPerDispatch) *
        sizeof(terrain::sparseSdf::SparseSdfBrickBakeJob) +
    static_cast<std::size_t>(terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity) * sizeof(std::uint32_t) +
    static_cast<std::size_t>(gpuSurfelMaximumSmallVisibleCount) * sizeof(std::uint32_t) +
    static_cast<std::size_t>(gpuSurfelIndirectAndCounterWordCount) * sizeof(std::uint32_t) +
    gpuSurfelFallbackHiZTextureBytes;

[[nodiscard]] constexpr std::uint32_t computeGpuSurfelScreenTileCount(std::uint32_t viewportWidthPixels,
                                                                      std::uint32_t viewportHeightPixels) noexcept {
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U) {
        return 0U;
    }
    const std::uint32_t tileCountX = (viewportWidthPixels + gpuSurfelTileSizePixels - 1U) / gpuSurfelTileSizePixels;
    const std::uint32_t tileCountY = (viewportHeightPixels + gpuSurfelTileSizePixels - 1U) / gpuSurfelTileSizePixels;
    return tileCountX * tileCountY;
}

[[nodiscard]] constexpr std::size_t computeGpuSurfelTotalGpuBytesForTileCount(std::uint32_t tileCount) noexcept {
    return gpuSurfelFixedPoolGpuBytes +
           static_cast<std::size_t>(tileCount) * (2ULL + gpuSurfelMaximumEntriesPerTile) * sizeof(std::uint32_t);
}

static_assert(gpuSurfelPoolCapacity == 3'276'800U);
static_assert(gpuSurfelFixedPoolGpuBytes + static_cast<std::size_t>(gpuSurfelMaximumSupportedTileCount) *
                                               (2ULL + gpuSurfelMaximumEntriesPerTile) * sizeof(std::uint32_t) <=
              gpuSurfelMaximumAllowedGpuBytes);

} // namespace derivean::render::gpuSurfels
