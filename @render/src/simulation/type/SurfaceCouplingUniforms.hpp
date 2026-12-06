#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct SurfaceCouplingUniforms {
    std::uint32_t fineDomainIndex = 0U;
    std::uint32_t coarseDomainIndex = 1U;
    std::uint32_t couplingDirection = 0U;
    std::uint32_t reservedPadding = 0U;
    float fineReferenceDepthMeters = 4.0f;
    float coarseReferenceDepthMeters = 16.0f;
    float boundaryBlendWeight = 0.45f;
    float restrictionBlendWeight = 0.35f;
};

} // namespace derivean::render::simulation
