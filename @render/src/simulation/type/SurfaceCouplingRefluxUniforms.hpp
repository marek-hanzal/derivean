#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct SurfaceCouplingRefluxUniforms {
    std::uint32_t fineDomainIndex = 0U;
    std::uint32_t coarseDomainIndex = 1U;
    std::uint32_t scratchStartOffset = 0U;
    std::uint32_t scratchEntryCount = 496U;
    float coarseReferenceDepthMeters = 16.0f;
    float coarseCellAreaSquareMeters = 1.0f;
    float reservedPadding0 = 0.0f;
    float reservedPadding1 = 0.0f;
};

} // namespace derivean::render::simulation
