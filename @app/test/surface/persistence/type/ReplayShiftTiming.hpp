#pragma once

namespace derivean::application::test::replay_contract {

struct ReplayShiftTiming {
    double transitionMilliseconds = 0.0;
    double worstPreparationMilliseconds = 0.0;
    double worstGpuStepMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int frameCount = 0;
};

}
