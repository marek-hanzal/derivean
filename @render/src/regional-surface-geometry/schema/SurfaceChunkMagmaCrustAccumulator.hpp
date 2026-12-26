#pragma once

#include <array>
#include <cstdint>

namespace derivean::render::world {

struct SurfaceChunkMagmaCrustAccumulator {
    std::array<float, 4U> cornerBulkTemperaturesKelvin{};
    std::array<bool, 4U> cornerHasAuthoritativeMoltenPlate{};
    double bulkTemperatureWeightSum = 0.0;
    double weightedBulkTemperatureKelvin = 0.0;
    std::uint32_t authoritativeVertexCount = 0U;
    bool anyLiveSurfaceEditOverride = false;
};

} // namespace derivean::render::world
