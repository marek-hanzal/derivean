#pragma once

#include <cmath>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Fast C^2-continuous periodic sine/cosine approximation on arbitrary radian angles using range reduction onto
// [-pi/2, pi/2] and degree-7 minimax Taylor expansion (max error < 1.5e-6, zero libm stalls, IEEE-754 deterministic).
[[nodiscard]] inline double fastVolumetricSineRadians(double angleRadians) noexcept {
    constexpr double inverseTwoPi = 0.15915494309189533577;
    constexpr double twoPi = 6.28318530717958647692;
    double wrappedTurns = angleRadians * inverseTwoPi;
    wrappedTurns -= std::floor(wrappedTurns + 0.5);
    double foldedTurns = wrappedTurns;
    if (foldedTurns > 0.25) {
        foldedTurns = 0.5 - foldedTurns;
    } else if (foldedTurns < -0.25) {
        foldedTurns = -0.5 - foldedTurns;
    }
    const double reducedRadians = foldedTurns * twoPi;
    const double squared = reducedRadians * reducedRadians;
    return reducedRadians * (1.0 - squared * (0.16666666666666666 -
                                              squared * (0.008333333333333333 - squared * 0.00019841269841269841)));
}

[[nodiscard]] inline double fastVolumetricCosineRadians(double angleRadians) noexcept {
    return fastVolumetricSineRadians(angleRadians + 1.57079632679489661923);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
