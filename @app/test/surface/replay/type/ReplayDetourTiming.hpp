#pragma once

namespace derivean::application::test::replay_contract {

struct ReplayDetourTiming {
    double transitionMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int frameCount = 0;
};

}
