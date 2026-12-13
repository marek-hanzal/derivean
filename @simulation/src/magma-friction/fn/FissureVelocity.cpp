#include "magma-friction/fn/FissureVelocity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

std::optional<double> fissureVelocityMetersPerSecond(double pressureGradientPascalsPerMeter, double widthMeters,
                                                     double densityKilogramsPerCubicMeter,
                                                     double viscosityPascalSeconds) noexcept {
    if (!(std::isfinite(pressureGradientPascalsPerMeter) && widthMeters >= 0. && std::isfinite(widthMeters) &&
          densityKilogramsPerCubicMeter > 0. && std::isfinite(densityKilogramsPerCubicMeter) &&
          viscosityPascalSeconds > 0. && std::isfinite(viscosityPascalSeconds))) {
        return std::nullopt;
    }
    if (pressureGradientPascalsPerMeter <= 0. || widthMeters == 0.) {
        return 0.;
    }

    // Wilson & Head (1981), equations 1–3 and 11–14. With w = 2r and net gradient G,
    // G w = (A/2) μ u / w + (K/2) ρ u². K estimates unresolved wall roughness.
    constexpr double fissureFactor = 24.;
    constexpr double turbulentFriction = 0.01;
    // Factor out powers of two before forming G w or the discriminant.
    // Either may overflow or underflow while the speed is representable.
    int gradientExponent, widthExponent, densityExponent, viscosityExponent;
    const double gradient = std::frexp(pressureGradientPascalsPerMeter, &gradientExponent);
    const double width = std::frexp(widthMeters, &widthExponent);
    const double density = std::frexp(densityKilogramsPerCubicMeter, &densityExponent);
    const double viscosity = std::frexp(viscosityPascalSeconds, &viscosityExponent);

    // Divide both terms in the root by the same resistance scale. One of
    // them stays near unity even when the other is too small to contribute.
    const double drivingPressure = gradient * width;
    const int pressureExponent = gradientExponent + widthExponent;
    const int linearExponent = viscosityExponent - widthExponent;
    const int productExponent = pressureExponent + densityExponent;
    const int resistanceExponent = std::max(linearExponent, productExponent / 2);
    const double halfLinear =
        std::scalbn(0.25 * fissureFactor * viscosity / width, linearExponent - resistanceExponent);
    const double quadraticProduct =
        std::scalbn(0.5 * turbulentFriction * density * drivingPressure, productExponent - 2 * resistanceExponent);

    // Rationalize the positive root to retain even a weak drive in a narrow fissure.
    const double resistance = halfLinear + std::sqrt(halfLinear * halfLinear + quadraticProduct);
    const double velocityMetersPerSecond =
        std::scalbn(drivingPressure / resistance, pressureExponent - resistanceExponent);
    if (!(velocityMetersPerSecond > 0. && std::isfinite(velocityMetersPerSecond))) {
        return std::nullopt;
    }
    return velocityMetersPerSecond;
}

} // namespace derivean::simulation::planet
