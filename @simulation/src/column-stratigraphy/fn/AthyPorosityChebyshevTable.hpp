// Compact 1,536-byte consteval 4x6 tiled bicubic Chebyshev tensor warm-start for Athy (1930) / Sclater & Christie
// (1980) self-compacted depositional porosity u = phi_0 * (1 - exp(-(s + u))) where u = y - s is the dimensionless
// pore-space thickness. Compactifying cc = s / (s + 1 - phi_0) maps ALL s in [0, +inf) smoothly onto [0, 1] with
// bounded O(1) curvature so 1 exact safeguarded Newton step achieves < 6e-8 accuracy everywhere (4 exp() -> 1 exp()).
// See Clenshaw (1955) and Mason & Handscomb (2003) in docs/credits.md.
#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/fn/ChebyshevTensorApproximation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy::detail {

inline constexpr double athyTensorMaximumSurfacePorosity = static_cast<double>(maximumStratigraphicPorosityFraction);

// Exact dimensionless pore-excess ratio r(phi_0, cc) = (1 - exp(-(s + u))) / cc = u / (phi_0 * cc), where
// cc = s / (s + 1 - phi_0) in [0, 1] and u solves u = phi_0 * (1 - exp(-(s + u))). Equals 1.0 at both limits cc -> 0
// and cc -> 1, eliminating domain-boundary branches and 0/0 singularities at phi_0 = 0.
[[nodiscard]] consteval double solveAthyPoreExcessRatioAtNode(double surfacePorosity,
                                                              double compactCoordinate) noexcept {
    if (!(compactCoordinate > 0.0) || compactCoordinate >= 1.0 - 1.0e-12) {
        return 1.0;
    }
    const double initialDimensionlessBulk = compactCoordinate / (1.0 - compactCoordinate);
    const double dimensionlessSolid = initialDimensionlessBulk * (1.0 - surfacePorosity);
    if (!(dimensionlessSolid > 0.0)) {
        return 1.0;
    }
    if (dimensionlessSolid >= 60.0) {
        return 1.0 / compactCoordinate;
    }
    double dimensionlessBulk = initialDimensionlessBulk;
    for (int iteration = 0; iteration < 24; ++iteration) {
        const double clampedBulk = dimensionlessBulk > 60.0 ? 60.0 : dimensionlessBulk;
        const double exponentialFactor = thermodynamics::compileTimeExponential(-clampedBulk);
        const double residual = dimensionlessBulk - surfacePorosity * (1.0 - exponentialFactor) - dimensionlessSolid;
        const double derivative = 1.0 - surfacePorosity * exponentialFactor;
        const double step = residual / (derivative > 0.05 ? derivative : 0.05);
        dimensionlessBulk -= step;
        if (dimensionlessBulk < dimensionlessSolid) {
            dimensionlessBulk = dimensionlessSolid;
        }
        if (thermodynamics::compileTimeAbsoluteValue(step) <= 1.0e-15 * (1.0 + dimensionlessBulk)) {
            break;
        }
    }
    const double clampedFinal = dimensionlessBulk > 60.0 ? 60.0 : dimensionlessBulk;
    return (1.0 - thermodynamics::compileTimeExponential(-clampedFinal)) / compactCoordinate;
}

inline constexpr thermodynamics::TiledBicubicChebyshevTensor<4U, 6U> athyPoreExcessRatioTensor =
    thermodynamics::buildTiledBicubicChebyshevTensor<4U, 6U>(
        0.0, athyTensorMaximumSurfacePorosity, 0.0, 1.0,
        [](double surfacePorosity, double compactCoordinate) consteval noexcept {
            return solveAthyPoreExcessRatioAtNode(surfacePorosity, compactCoordinate);
        });

inline constexpr std::size_t athyPorosityChebyshevTableBytes = sizeof(athyPoreExcessRatioTensor.tiles);

static_assert(athyPorosityChebyshevTableBytes == 1536U,
              "Athy porosity 2D Chebyshev table must be 1,536 bytes (< 2 KB)");

} // namespace derivean::simulation::columnStratigraphy::detail
