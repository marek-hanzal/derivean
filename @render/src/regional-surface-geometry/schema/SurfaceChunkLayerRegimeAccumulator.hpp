#pragma once

#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::world {

struct SurfaceChunkLayerRegimeAccumulator {
    std::array<float, 6U> dryLithologyWeights{};
    std::array<float, 6U> allVertexLithologyWeights{};
    std::array<float, 6U> vegetationRegimeWeights{};
    std::array<float, 7U> soilRegimeWeights{};
    std::array<engine::surfaceExplorer::SurfaceMaterialLayerStack, 4U> cornerLayerStacks{};
    std::uint32_t dryLandVertexCount = 0U;
};

} // namespace derivean::render::world
