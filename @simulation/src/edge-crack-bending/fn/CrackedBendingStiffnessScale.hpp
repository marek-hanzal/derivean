#pragma once

#include "edge-crack-bending/fn/EdgeCrackBendingGeometry.hpp"

#include <numbers>

namespace derivean::simulation::edgeCrackBending {

// Series combination of intact cell rotation and a single open edge crack, with a/h inside the calibrated range.
[[nodiscard]] inline double crackedBendingStiffnessScale(
    double depthFraction, double thicknessMeters, double cellLengthMeters) noexcept {
    double normalizedComplianceIntegral = 0.0;
    // Exactly integrate x*Y(x)^2 by multiplying the weighted coefficients of the polynomial.
    double outerWeight = depthFraction;
    for (std::size_t outer = 0; outer < bendingGeometryCoefficients.size(); ++outer, outerWeight *= depthFraction) {
        double innerWeight = depthFraction;
        for (std::size_t inner = 0; inner < bendingGeometryCoefficients.size(); ++inner, innerWeight *= depthFraction) {
            normalizedComplianceIntegral += bendingGeometryCoefficients[outer] * bendingGeometryCoefficients[inner] *
                outerWeight * innerWeight / static_cast<double>(outer + inner + 2);
        }
    }
    const double complianceRatio = 6.0 * std::numbers::pi * (thicknessMeters / cellLengthMeters) * normalizedComplianceIntegral;
    return 1.0 / (1.0 + complianceRatio);
}

} // namespace derivean::simulation::edgeCrackBending
