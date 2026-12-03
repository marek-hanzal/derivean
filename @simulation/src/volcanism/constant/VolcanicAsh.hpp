#pragma once

#include <array>

namespace derivean::volcanism {

// See the ash size and wet aggregation entries in docs/credits/volcanism.md.
struct AshGrainClass {
    double share, settlingMS, injectionShare, extinctionM2Kg, diffusivityM2S;
};
inline constexpr std::array AshGrains{
    AshGrainClass{0.35, 8.0, 0.16, 0.4, 600.0},
    AshGrainClass{0.62, 1.0, 0.58, 5.0, 1300.0},
    AshGrainClass{0.03, 0.02, 0.78, 145.0, 2600.0},
};

} // namespace derivean::volcanism
