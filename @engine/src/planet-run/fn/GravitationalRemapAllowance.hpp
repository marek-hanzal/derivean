#pragma once
#include <cmath>
#include <limits>

namespace derivean::engine::planetRun {
[[nodiscard]] inline double gravitationalRemapAllowanceJoules(double originalJoules) noexcept {
    // A partition preserves the binding field. Allow two S05 integration tolerances plus the
    // S09e restriction tolerance and reduction rounding (docs/planet-adaptation.md).
    constexpr double relativeEnergyAllowance = 2e-4 + 1e-10 + 1024 * std::numeric_limits<double>::epsilon();
    return relativeEnergyAllowance * std::abs(originalJoules);
}
} // namespace derivean::engine::planetRun
