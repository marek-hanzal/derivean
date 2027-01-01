#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang SparseSdfGridUniforms (384 bytes, 24 x 16B std140 aligned, zero bare float3).
struct alignas(16) SparseSdfGridUniforms {
    glm::ivec4 anchorWorldWholeMetersAndSeedLow{0, 0, 0, 0};
    glm::vec4 anchorWorldFractionAndSeedHigh{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 chartEastWorldAndRadius{1.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::vec4 chartUpWorldAndBandACutout{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartSouthWorldAndBandAOuter{0.0f, 0.0f, 1.0f, sparseSdfBandAOuterRadiusMeters};
    glm::vec4 observerChartAndElapsedSeconds{0.0f, 0.0f, 0.0f, 0.0f};
    // xy = originChartMeters (originCell * cellSpacing), z = cellSpacingMeters, w = bit_cast<float>(wrapX | wrapZ<<16).
    std::array<glm::vec4, sparseSdfClipmapRingCount> clipmapRingOriginsAndSpacing{};
    // x = ringGridSide (128), y = ringCount (<=9), z = reserved, w = gridFlags | (minValidRing<<8).
    glm::uvec4 clipmapDimensionsAndCounts{sparseSdfClipmapRingSide, sparseSdfClipmapRingCount, 0U, 0U};
    glm::ivec4 ringBrickOrigin0AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin1AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin2AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin3AndEdge{0, 0, 0, 0};
    glm::uvec4 ringGridDimensions01{32U, 24U, 32U, 24U};
    glm::uvec4 ringGridDimensions23{32U, 24U, 40U, 32U};
    glm::uvec4 atlasGridDimensionsAndReserved{sparseSdfAtlasBricksX, sparseSdfAtlasBricksY, sparseSdfAtlasBricksZ,
                                              sparseSdfIndirectionZSliceStride};
    // x = activeBricksMinimumElevationMeters - 24 m, y = activeBricksMaximumElevationMeters + 24 m,
    // z = validFlag, w = environmentalLapseRateKelvinPerMeter (0.0 when airless).
    glm::vec4 activeBrickVerticalBoundsAndLapseRate{-1.0e6f, 1.0e6f, 0.0f, 0.0f};
};

static_assert(sizeof(SparseSdfGridUniforms) == 384U && alignof(SparseSdfGridUniforms) == 16U);

} // namespace derivean::terrain::sparseSdf
