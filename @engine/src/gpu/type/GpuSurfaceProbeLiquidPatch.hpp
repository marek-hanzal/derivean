#pragma once

#include "gpu/type/GpuSurfaceProbeLiquidColumn.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::gpu {

// The D0 liquid patch covers 8 m across the probe. The fine height patches occupy the central 4 m.
constexpr std::uint32_t kGpuSurfaceProbeLiquidPatchDimension = 64U;
constexpr std::size_t kGpuSurfaceProbeLiquidPatchCellCount =
    static_cast<std::size_t>(kGpuSurfaceProbeLiquidPatchDimension) * kGpuSurfaceProbeLiquidPatchDimension;

struct GpuSurfaceProbeLiquidPatch {
    std::array<GpuSurfaceProbeLiquidColumn, kGpuSurfaceProbeLiquidPatchCellCount> columns;
    float minimumRelativeEastMeters;
    float minimumRelativeNorthMeters;
    float validFlag;
    float padding;
};

static_assert(offsetof(GpuSurfaceProbeLiquidPatch, minimumRelativeEastMeters) ==
              kGpuSurfaceProbeLiquidPatchCellCount * sizeof(GpuSurfaceProbeLiquidColumn));
static_assert(sizeof(GpuSurfaceProbeLiquidPatch) ==
              kGpuSurfaceProbeLiquidPatchCellCount * sizeof(GpuSurfaceProbeLiquidColumn) + 4U * sizeof(float));
static_assert(std::is_trivially_copyable_v<GpuSurfaceProbeLiquidPatch>);

} // namespace derivean::engine::gpu
