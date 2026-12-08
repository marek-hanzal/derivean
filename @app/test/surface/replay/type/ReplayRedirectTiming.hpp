#pragma once

#include <cstdint>

namespace derivean::application::test::replay_contract {

struct ReplayRedirectTiming {
    double worstPreparationMilliseconds = 0.0;
    double worstGpuStepMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int worstFrameIndex = -1;
    std::uint32_t worstFrameEventCount = 0;
    double worstFrameEncodeMilliseconds = 0.0;
    double worstFrameSubmitMilliseconds = 0.0;
    double worstFrameWaitMilliseconds = 0.0;
    double worstFrameTrackMilliseconds = 0.0;
    int frameCount = 0;
};

}
