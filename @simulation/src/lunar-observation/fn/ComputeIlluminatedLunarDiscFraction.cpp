#include "lunar-observation/fn/ComputeIlluminatedLunarDiscFraction.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

double computeIlluminatedLunarDiscFraction(double phaseCosine, double sineAngularRadius) noexcept {
    const double absolutePhaseCosine = std::abs(phaseCosine);
    const double phaseSine = std::sqrt(std::max(0.0, 1.0 - absolutePhaseCosine * absolutePhaseCosine));
    if (sineAngularRadius >= phaseSine) {
        return phaseCosine >= 0.0 ? 1.0 : 0.0;
    }

    // Normalize the projected limb to a unit circle. Projecting the terminator
    // circle through the observer gives an ellipse displaced from the limb center.
    const double limbScale = std::sqrt(1.0 - sineAngularRadius * sineAngularRadius);
    const double ellipseScale = 1.0 - sineAngularRadius * sineAngularRadius * phaseSine * phaseSine;
    const double ellipseHorizontalRadius = limbScale * absolutePhaseCosine / ellipseScale;
    const double ellipseVerticalRadius = limbScale / std::sqrt(ellipseScale);
    const double ellipseCenter = -sineAngularRadius * phaseSine * ellipseHorizontalRadius;

    // Integrate the lesser disk component between the projected terminator and
    // limb. The two curves join where the sphere is tangent to the sightline.
    const double contactX = std::clamp(sineAngularRadius * absolutePhaseCosine / (phaseSine * limbScale), 0.0, 1.0);
    const double contactY = std::sqrt(1.0 - contactX * contactX);
    const double normalizedHeight = std::clamp(contactY / ellipseVerticalRadius, 0.0, 1.0);
    const double circleIntegral = contactX * contactY + std::asin(contactY);
    const double ellipseIntegral =
        ellipseHorizontalRadius * (contactY * std::sqrt(1.0 - normalizedHeight * normalizedHeight) +
                                   ellipseVerticalRadius * std::asin(normalizedHeight));
    const double lesserFraction =
        std::clamp((circleIntegral + 2.0 * ellipseCenter * contactY - ellipseIntegral) / std::numbers::pi, 0.0, 0.5);
    return phaseCosine >= 0.0 ? 1.0 - lesserFraction : lesserFraction;
}

} // namespace derivean::simulation::astronomy
