#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang GpuGeologicalHorizon (32 bytes, 2 x 16B std140; pure uint32 metadata avoids subnormal float flushing).
struct alignas(16) GpuGeologicalHorizon {
    glm::vec4 depthThicknessHardnessBrittleness{0.0f, 100.0f, 0.5f, 0.5f};
    float linearAlbedoRed = 0.35f;
    float linearAlbedoGreen = 0.35f;
    float linearAlbedoBlue = 0.35f;
    std::uint32_t packedMetadata = 0U;
};

static_assert(sizeof(GpuGeologicalHorizon) == 32U && alignof(GpuGeologicalHorizon) == 16U);

} // namespace derivean::terrain::sparseSdf
