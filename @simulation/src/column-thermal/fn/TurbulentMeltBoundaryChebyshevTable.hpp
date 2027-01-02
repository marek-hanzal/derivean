// Compact 1,024-byte consteval 4x4 tiled bicubic Chebyshev tensor warm-start for the turbulent melt boundary
// drop R * (T_int - u^3)^4 - F_down - P_turb * u^4 = 0 in u = (T_int - T_skin)^(1/3). Parameterizing directly in
// (fluxFraction = F_down / (R*T_int^4), compactLambda = u_rad^3 / (T_int + u_rad^3)) aligns the u_rad^3 == T_int
// scaling boundary exactly with tile boundary tau = 0.5 and eliminates std::cbrt + std::sqrt(std::sqrt(F_down/R)) from
// the hot path. See Clenshaw (1955) and Mason & Handscomb (2003) in docs/credits.md.
#pragma once

#include "thermodynamics/fn/ChebyshevTensorApproximation.hpp"

#include <cstddef>

namespace derivean::simulation::columnThermal::detail {

// Tiles compactLambda in [0, 0.5] store u / u_rad (zero cbrt needed); tiles in [0.5, 1.0] store u / cbrt(T_int).
// Because 0.5 sits identically on the boundary between tile 1 and tile 2, every bicubic tile is smooth.
[[nodiscard]] consteval double solveDimensionlessTurbulentMeltBoundaryRatio(double fluxFraction,
                                                                            double compactLambda) noexcept {
    if (fluxFraction >= 1.0 - 1.0e-12 || compactLambda >= 1.0 - 1.0e-12) {
        return 0.0;
    }
    if (compactLambda <= 1.0e-12) {
        return 1.0;
    }
    const double lambda = compactLambda / (1.0 - compactLambda);
    const double oneMinusFlux = 1.0 - fluxFraction;
    double low = 0.0;
    double high = 1.0;
    if (compactLambda <= 0.5) {
        for (int iteration = 0; iteration < 60; ++iteration) {
            const double midpoint = 0.5 * (low + high);
            const double midpointSquared = midpoint * midpoint;
            const double skinRatio = 1.0 - lambda * midpointSquared * midpoint;
            const double skinSquared = skinRatio * skinRatio;
            const double residual = (skinRatio > 0.0 ? (skinSquared * skinSquared) : 0.0) - fluxFraction -
                                    oneMinusFlux * midpointSquared * midpointSquared;
            if (residual > 0.0) {
                low = midpoint;
            } else {
                high = midpoint;
            }
        }
        return 0.5 * (low + high);
    }
    const double inverseLambdaFourThirds = thermodynamics::compileTimePower(lambda, -4.0 / 3.0);
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double midpoint = 0.5 * (low + high);
        const double midpointSquared = midpoint * midpoint;
        const double skinRatio = 1.0 - midpointSquared * midpoint;
        const double skinSquared = skinRatio * skinRatio;
        const double residual = (skinRatio > 0.0 ? (skinSquared * skinSquared) : 0.0) - fluxFraction -
                                oneMinusFlux * inverseLambdaFourThirds * midpointSquared * midpointSquared;
        if (residual > 0.0) {
            low = midpoint;
        } else {
            high = midpoint;
        }
    }
    return 0.5 * (low + high);
}

inline constexpr thermodynamics::TiledBicubicChebyshevTensor<4U, 4U> turbulentMeltBoundaryMultiplierTensor =
    thermodynamics::buildTiledBicubicChebyshevTensor<4U, 4U>(
        0.0, 1.0, 0.0, 1.0, [](double fluxFraction, double compactLambda) consteval noexcept {
            return solveDimensionlessTurbulentMeltBoundaryRatio(fluxFraction, compactLambda);
        });

inline constexpr std::size_t turbulentMeltBoundaryChebyshevTableBytes =
    sizeof(turbulentMeltBoundaryMultiplierTensor.tiles);

static_assert(turbulentMeltBoundaryChebyshevTableBytes == 1024U,
              "Turbulent melt boundary 2D Chebyshev table must be 1,024 bytes");

} // namespace derivean::simulation::columnThermal::detail
