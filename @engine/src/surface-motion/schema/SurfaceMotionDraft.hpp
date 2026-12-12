#pragma once

#include "surface-motion/schema/SurfaceMotionTimeline.hpp"
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

// Only the owner appends timed inputs during a step. The prefix visible at
// dispatch is immutable until commit, including transitions at the deadline.
struct SurfaceMotionDraft {
    SurfaceMotionTimeline timeline;
    std::size_t admittedInputCount;
};

} // namespace derivean::engine::surfaceExplorer
