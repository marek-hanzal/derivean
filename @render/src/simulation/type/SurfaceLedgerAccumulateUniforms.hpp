#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct SurfaceLedgerAccumulateUniforms {
    std::uint32_t targetDomainIndex = 0U;
    std::uint32_t scratchStartOffset = 0U;
    std::uint32_t scratchEntryCount = 4096U;
    std::uint32_t scratchRadiatedEnthalpyResidualStartOffset = 0U;
};

} // namespace derivean::render::simulation
