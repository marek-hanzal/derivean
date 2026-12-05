#pragma once

namespace derivean::isostasy {

struct FlexureSolveStatus {
    bool converged{true};
    int iterations{};
    double relativeResidual{};
    bool coupledConverged{true};   // hydro-isostatic water-load closure across ocean, detached pools & freshwater
    double coupledWaterDeltaM{};   // max post-settlement water-head/depth change (m) seen by flexure
};

} // namespace derivean::isostasy
