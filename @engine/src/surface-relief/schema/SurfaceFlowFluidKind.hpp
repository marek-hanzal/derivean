#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Physical fluid phase simulated by a local surface-flow tile and published in LocalSurfaceFlowSnapshot.
enum class SurfaceFlowFluidKind : std::uint8_t {
    Magma = 0U,
    Water = 1U,
};

} // namespace derivean::engine::surfaceExplorer
