#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct SurfaceCouplingUniforms {
    std::uint32_t fineDomainIndex = 0U;
    std::uint32_t coarseDomainIndex = 1U;
    std::uint32_t couplingDirection = 0U;
    std::uint32_t dispatchGroupCountX = 64U;
    float fineReferenceDepthMeters = 4.0f;
    float coarseReferenceDepthMeters = 16.0f;
    float boundaryBlendWeight = 0.45f;
    float restrictionBlendWeight = 0.35f;
    float targetDomainCellAreaSquareMeters = 0.015625f;
    float relativeOffsetEastCoarseCells = 0.0f;
    float relativeOffsetNorthCoarseCells = 0.0f;
    std::uint32_t scratchWriteStartOffset = 0U;
    std::uint32_t ringMinimumEastIndex = 223U;
    std::uint32_t ringMaximumEastIndex = 288U;
    std::uint32_t ringMinimumNorthIndex = 223U;
    std::uint32_t ringMaximumNorthIndex = 288U;
};

} // namespace derivean::render::simulation
