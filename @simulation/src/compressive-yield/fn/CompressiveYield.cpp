#include "compressive-yield/fn/CompressiveYield.hpp"

#include "silicate-strength/fn/ShearStrength.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

std::optional<CompressiveYield> compressiveYield(double compressionPascals, double connectedFraction,
                                                 double thicknessMeters,
                                                 double pressureGradientPascalsPerMeter) noexcept {
    const double basalPressurePascals = pressureGradientPascalsPerMeter * thicknessMeters;
    if (!(std::isfinite(compressionPascals) && connectedFraction >= 0. && connectedFraction <= 1. &&
          thicknessMeters > 0. && std::isfinite(thicknessMeters) && pressureGradientPascalsPerMeter >= 0. &&
          basalPressurePascals <= silicate::maximumPressurePascals)) {
        return std::nullopt;
    }

    // In horizontal and vertical principal axes, project the traction of
    // diag(horizontal, vertical) on (cos θ, sin θ) onto (sin θ, -cos θ).
    // The difference times sin θ cos θ reaches half the difference at 45°.
    const double shearPascals = 0.5 * compressionPascals;
    const double surfaceStrengthPascals = silicate::shearStrengthPascals(0., connectedFraction);
    if (connectedFraction == 0. || shearPascals <= surfaceStrengthPascals) {
        return CompressiveYield{};
    }

    // Invert the rising branch up to the shear load or the cap. Subtract
    // before dividing to resolve loads just above the connected cohesion.
    constexpr double capPressurePascals =
        (silicate::ductileLimitPascals - silicate::cohesionPascals) / silicate::pressureSlope;
    const double capStrengthPascals = silicate::ductileLimitPascals * connectedFraction;
    const double risingFraction = (std::min(shearPascals, capStrengthPascals) - surfaceStrengthPascals) /
                                  (capStrengthPascals - surfaceStrengthPascals);
    const double risingPressurePascals = capPressurePascals * risingFraction;
    const double risingDepthMeters = risingPressurePascals < basalPressurePascals
                                         ? risingPressurePascals / pressureGradientPascalsPerMeter
                                         : thicknessMeters;

    // Equality stops at the first contact with the plateau. Only a strict
    // excess admits the rest. The extra depth has zero net force at equality.
    const double depthMeters = shearPascals > capStrengthPascals ? thicknessMeters : risingDepthMeters;
    const double endStrengthPascals =
        std::min(shearPascals, silicate::shearStrengthPascals(basalPressurePascals, connectedFraction));
    // The equivalent horizontal stress difference is twice the shear limit.
    // Integrate the linear part as a trapezoid and the plateau as a rectangle.
    double resistanceNewtonsPerMeter = (surfaceStrengthPascals + endStrengthPascals) * risingDepthMeters +
                                       2. * capStrengthPascals * (depthMeters - risingDepthMeters);
    const double appliedNewtonsPerMeter = compressionPascals * depthMeters;
    // Above onset the integral is strictly below the load. When both round
    // alike, take the adjacent lower resistance so even a fused subtraction
    // preserves the sign. This changes only a tie, by one binary64 spacing.
    if (resistanceNewtonsPerMeter == appliedNewtonsPerMeter) {
        resistanceNewtonsPerMeter = std::nextafter(appliedNewtonsPerMeter, 0.);
    }
    if (!(resistanceNewtonsPerMeter > 0. && resistanceNewtonsPerMeter < appliedNewtonsPerMeter &&
          std::isfinite(appliedNewtonsPerMeter))) {
        return std::nullopt;
    }
    return CompressiveYield{depthMeters, resistanceNewtonsPerMeter};
}

} // namespace derivean::simulation::planet
