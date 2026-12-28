#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/BreaklineFeatureSegment.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Authoritative 16 m stratified relief tile input for Band B breakline-aligned adaptive meshlet compilation.
struct StratifiedReliefTileInput {
    std::uint32_t gridPointCountEast = 0U;
    std::uint32_t gridPointCountSouth = 0U;
    double originEastMeters = 0.0;
    double originSouthMeters = 0.0;
    double nodeSpacingMeters = defaultMesoscaleTileSpacingMeters;
    std::vector<double> surfaceElevationMeters;
    std::vector<double> shearDiscontinuityDisplacementMeters;
    std::vector<double> drainageAccumulationSquareMeters;
    std::vector<BreaklineFeatureSegment> explicitBreaklines;
    CompiledStratigraphicShellBlock stratigraphicShellBlock{};
};

} // namespace derivean::engine::breaklineMeshlets
