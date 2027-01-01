#pragma once

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct ToroidalClipmapRingState {
    std::uint32_t gridSide = 0U;
    std::uint32_t bufferBaseCellOffset = 0U;
    float cellSpacingMeters = 1.0f;
    std::int32_t originCellX = 0;
    std::int32_t originCellZ = 0;
    float preservedOriginEastMeters = 0.0f;
    float preservedOriginSouthMeters = 0.0f;
    bool hasPreservedOriginChartMeters = false;
    bool initialized = false;
};

} // namespace derivean::terrain::sparseSdf
