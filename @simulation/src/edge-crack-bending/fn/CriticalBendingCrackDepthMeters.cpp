#include "edge-crack-bending/fn/CriticalBendingCrackDepthMeters.hpp"

#include "edge-crack-bending/constant/EdgeCrackBendingRange.hpp"
#include "edge-crack-bending/fn/EdgeCrackBendingGeometry.hpp"

#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::edgeCrackBending {
std::optional<double> criticalBendingCrackDepthMeters(double surfaceTensionPascals,
    double thicknessMeters, double toughnessPascalRootMeters) noexcept {
    if (!std::isfinite(surfaceTensionPascals) || surfaceTensionPascals <= 0.0 ||
        !std::isfinite(thicknessMeters) || thicknessMeters <= 0.0 ||
        !std::isfinite(toughnessPascalRootMeters) || toughnessPascalRootMeters <= 0.0) return std::nullopt;

    const double normalizedToughness = (toughnessPascalRootMeters / surfaceTensionPascals) /
        (std::sqrt(std::numbers::pi) * std::sqrt(thicknessMeters));
    if (normalizedToughness > normalizedBendingStressIntensity(maximumCalibratedCrackDepthFraction)) return std::nullopt;

    // Intensity increases through the fit's full interval. Resolve depth to 1e-8 of skin thickness.
    constexpr double depthFractionResolution = 1.0e-8;
    double shallowerFraction = 0.0;
    double deeperFraction = maximumCalibratedCrackDepthFraction;
    while (deeperFraction - shallowerFraction > depthFractionResolution) {
        const double middleFraction = std::midpoint(shallowerFraction, deeperFraction);
        if (normalizedBendingStressIntensity(middleFraction) < normalizedToughness) {
            shallowerFraction = middleFraction;
        } else {
            deeperFraction = middleFraction;
        }
    }
    return thicknessMeters * deeperFraction;
}

} // namespace derivean::simulation::edgeCrackBending
