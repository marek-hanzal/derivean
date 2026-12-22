#pragma once

#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

struct BolideSplashCandidateCell {
    std::size_t patchIndex = 0U;
    std::size_t cellIndex = 0U;
    double radialDistanceMeters = 0.0;
    double dropDepthMeters = 0.0;
    double rimWeight = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch
