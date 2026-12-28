#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"

#include <cstdint>

namespace derivean::engine::breaklineMeshlets {

// Classification of explicit terrain relief discontinuity lines preserved during Band B meshlet compilation.
enum class BreaklineFeatureKind : std::uint8_t {
    None = 0U,
    DiscontinuityCrest = 1U << 0U,
    DiscontinuityToe = 1U << 1U,
    SteepBenchCrown = 1U << 2U,
    SteepBenchToe = 1U << 3U,
    DrainageTalweg = 1U << 4U,
    RidgeCrest = 1U << 5U,
};

// Explicit 2D planform breakline segment (with optional exact crest/toe elevations) aligned onto Band B meshlet edges.
struct BreaklineFeatureSegment {
    double startEastMeters = 0.0;
    double startSouthMeters = 0.0;
    double endEastMeters = 0.0;
    double endSouthMeters = 0.0;
    double startElevationMeters = 0.0;
    double endElevationMeters = 0.0;
    bool hasExplicitElevation = false;
    BreaklineFeatureKind featureKind = BreaklineFeatureKind::DiscontinuityCrest;
    double penaltyWeight = defaultBreaklineQuadricPenaltyWeight;
};

} // namespace derivean::engine::breaklineMeshlets
