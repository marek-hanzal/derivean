#pragma once

namespace derivean::isostasy {

struct FlexureSolveStatus {
    bool converged{true};
    int iterations{};
    double relativeResidual{};
};

} // namespace derivean::isostasy
