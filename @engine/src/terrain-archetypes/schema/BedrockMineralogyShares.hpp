#pragma once

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Normalized bedrock mineralogy shares derived from authoritative planetary crust composition.
struct BedrockMineralogyShares {
    double normalizedFelsic = 0.55;
    double normalizedMafic = 0.30;
    double normalizedCarbonate = 0.15;
    std::uint8_t dominantVolumetricBedrockClass = surfaceExplorer::surfaceMatterClassIgneousGranite;
};

} // namespace derivean::engine::terrainArchetypes::detail
