#pragma once

#include <array>
#include <cstddef>
#include <span>

namespace derivean::simulation::crustalImpacts::detail {

// 16-point Gauss-Legendre quadrature nodes and weights on [-1, 1] (Abramowitz & Stegun Table 25.4).
inline constexpr std::array<double, 16U> gaussLegendreNodes{
    -0.98940093499164993260, -0.94457502307323257608, -0.86563120238783174388, -0.75540440835500303390,
    -0.61787624440264374845, -0.45801677765722738634, -0.28160355077925891323, -0.09501250983763744019,
    0.09501250983763744019,  0.28160355077925891323,  0.45801677765722738634,  0.61787624440264374845,
    0.75540440835500303390,  0.86563120238783174388,  0.94457502307323257608,  0.98940093499164993260,
};

inline constexpr std::array<double, 16U> gaussLegendreWeights{
    0.02715245941175409485, 0.06225352393864789286, 0.09515851168249278481, 0.12462897125553387205,
    0.14959598881657673208, 0.16915651939500253819, 0.18260341504492358887, 0.18945061045506849629,
    0.18945061045506849629, 0.18260341504492358887, 0.16915651939500253819, 0.14959598881657673208,
    0.12462897125553387205, 0.09515851168249278481, 0.06225352393864789286, 0.02715245941175409485,
};

template <typename Integrand>
[[nodiscard]] double integrateRadialSegments(std::span<const double> breakPoints, Integrand&& integrand) noexcept {
    double integralSum = 0.0;
    for (std::size_t segment = 0U; segment + 1U < breakPoints.size(); ++segment) {
        const double lower = breakPoints[segment];
        const double upper = breakPoints[segment + 1U];
        if (!(upper > lower)) {
            continue;
        }
        const double midpoint = 0.5 * (lower + upper);
        const double halfLength = 0.5 * (upper - lower);
        double segmentSum = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < gaussLegendreNodes.size(); ++nodeIndex) {
            const double normalizedRadius = midpoint + halfLength * gaussLegendreNodes[nodeIndex];
            segmentSum += gaussLegendreWeights[nodeIndex] * normalizedRadius * integrand(normalizedRadius);
        }
        integralSum += halfLength * segmentSum;
    }
    return integralSum;
}

// Piecewise-smooth Gauss-Legendre integration across each C^infinity subinterval of the crater profile:
// [0, 0.48], [0.48, 0.50], [0.50, 0.96], [0.96, 1.00], [1.00, 1.04], [1.04, 1.15], [1.15, outerRadiusMultiple].
template <typename Integrand>
[[nodiscard]] double integrateRadialProfileSegments(double outerRadiusMultiple, Integrand&& integrand) noexcept {
    const std::array<double, 8U> breakPoints{0.0, 0.48, 0.50, 0.96, 1.00, 1.04, 1.15, outerRadiusMultiple};
    return integrateRadialSegments(breakPoints, integrand);
}

} // namespace derivean::simulation::crustalImpacts::detail
