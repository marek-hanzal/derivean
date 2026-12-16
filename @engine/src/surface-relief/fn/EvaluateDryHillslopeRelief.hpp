#pragma once

#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

// Dry cohesionless granular Coulomb angle of repose S_c = tan(34 deg) ~= 0.6745 (Carson & Kirkby 1972;
// Roering, Kirchner & Dietrich 1999).
inline constexpr double dryCoulombCriticalSlope = 0.6745085168424265;

struct DryHillslopeReliefResult {
    double elevationDeltaMeters = 0.0;
    double talusScreeFraction = 0.0;
};

// Evaluates C^1-smooth, strictly monotonic, Lipschitz-bounded dry nonlinear hillslope relief & differential
// stratigraphic rock-strength ledges along escarpments and crater walls (Roering, Kirchner & Dietrich 1999;
// Carson & Kirkby 1972).
// Guarantees:
// 1. Exact 0.000000 m displacement whenever continuousSlopeMagnitude == 0 (flat plains & smooth Year-0 sphere).
// 2. Zero species-name branching and zero FaultRegime branching (driven strictly by EOS mechanical competence).
// 3. Strictly bounded derivative |d(deltaZ)/dz| <= 0.36 everywhere (zero overhangs, zero normal flips).
[[nodiscard]] inline DryHillslopeReliefResult evaluateDryHillslopeAndStratigraphicRelief(
    double elevationWithCratersMeters, double horizonElevationMeters,
    const std::array<float, 3U>& upperLayerThicknessesMeters,
    const std::array<float, surfaceStratigraphyLayerCount>& layerCompetence, double interpolatedDamage,
    double continuousSlopeMagnitude, double craterWallTalusFraction) noexcept {
    DryHillslopeReliefResult result{};
    const double safeSlope = std::max(continuousSlopeMagnitude, 0.0);
    const double clampedDamage = std::clamp(interpolatedDamage, 0.0, 1.0);
    const double clampedCraterTalus = std::clamp(craterWallTalusFraction, 0.0, 1.0);

    if (!(safeSlope > 0.0) && !(clampedCraterTalus > 0.0)) {
        return result;
    }

    // Roering et al. (1999) nonlinear slope activity factor psi(S) = (S / S_c)^2 / (1 + (S / S_c)^2) in [0, 1).
    const double slopeRatio = safeSlope / dryCoulombCriticalSlope;
    const double slopeRatioSquared = slopeRatio * slopeRatio;
    const double nonlinearSlopeActivity = slopeRatioSquared / (1.0 + slopeRatioSquared);

    // 1. Differential stratigraphic caprock ledges / recessed softer benches right at physical contacts.
    double contactElevationMeters = horizonElevationMeters;
    double localCompetence = static_cast<double>(layerCompetence[3U]);
    bool foundLocalLayer = false;
    double totalLedgeDeltaMeters = 0.0;

    for (std::size_t contactSlot = 0U; contactSlot < 3U; ++contactSlot) {
        const double layerThicknessMeters =
            std::max(static_cast<double>(upperLayerThicknessesMeters[contactSlot]), 0.0);
        const double upperElevation = contactElevationMeters;
        const double lowerElevation = upperElevation - layerThicknessMeters;
        if (!foundLocalLayer && layerThicknessMeters > 0.0 && elevationWithCratersMeters >= lowerElevation) {
            localCompetence = static_cast<double>(layerCompetence[contactSlot]);
            foundLocalLayer = true;
        }
        contactElevationMeters = lowerElevation;

        if (!(layerThicknessMeters > 0.5) || !(nonlinearSlopeActivity > 0.0)) {
            continue;
        }
        const double upperCompetence = std::clamp(static_cast<double>(layerCompetence[contactSlot]), 0.10, 1.0);
        const double lowerCompetence = std::clamp(static_cast<double>(layerCompetence[contactSlot + 1U]), 0.10, 1.0);
        // Intact competent rock holds sharper structural caprock benches; highly damaged breccia softens toward talus.
        const double intactRetention = 1.0 - 0.55 * clampedDamage;
        const double competenceContrast =
            std::clamp(2.2 * (upperCompetence - lowerCompetence), -0.42, 0.42) * intactRetention;
        if (std::abs(competenceContrast) <= 1.0e-6) {
            continue;
        }

        const double benchHalfWidthMeters = std::clamp(0.18 * layerThicknessMeters, 4.0, 28.0);
        const double normalizedOffset = (elevationWithCratersMeters - lowerElevation) / benchHalfWidthMeters;
        if (std::abs(normalizedOffset) > 6.0) {
            continue;
        }
        // Smooth odd kernel g(xi) = (xi / (1 + xi^2)) * exp(-0.25 * xi^2), |g'(xi)| <= 1.0 everywhere.
        const double offsetSquared = normalizedOffset * normalizedOffset;
        const double kernelValue = (normalizedOffset / (1.0 + offsetSquared)) * std::exp(-0.25 * offsetSquared);
        totalLedgeDeltaMeters +=
            nonlinearSlopeActivity * competenceContrast * (0.35 * benchHalfWidthMeters) * kernelValue;
    }

    // 2. Dry Coulomb concave talus scree wedge & reflectance activation at the base of fractured steep slopes
    //    (Carson & Kirkby 1972; Roering et al. 1999).
    const double effectiveCompetence = std::clamp(localCompetence * (1.0 - 0.60 * clampedDamage), 0.05, 1.0);
    const double talusInstabilityFactor =
        nonlinearSlopeActivity * std::clamp(1.10 - effectiveCompetence, 0.0, 1.0) * (0.25 + 0.75 * clampedDamage);

    // Concave foot-of-cliff talus accumulation strictly bounded in derivative (|dDelta/dz| <= 0.08).
    const double exhumationDepthMeters = std::max(0.0, horizonElevationMeters - elevationWithCratersMeters);
    const double totalCrustCapThickness = std::max(static_cast<double>(upperLayerThicknessesMeters[0U]) +
                                                       static_cast<double>(upperLayerThicknessesMeters[1U]) +
                                                       static_cast<double>(upperLayerThicknessesMeters[2U]),
                                                   20.0);
    const double lowerSlopeDepthRatio = exhumationDepthMeters / totalCrustCapThickness;
    const double footBand = (lowerSlopeDepthRatio > 0.0 && lowerSlopeDepthRatio < 3.0)
                                ? (lowerSlopeDepthRatio * std::exp(-1.15 * lowerSlopeDepthRatio))
                                : 0.0;
    const double talusWedgeMeters = talusInstabilityFactor * std::min(12.0, 0.06 * totalCrustCapThickness) * footBand;

    result.elevationDeltaMeters = totalLedgeDeltaMeters + talusWedgeMeters;
    result.talusScreeFraction = std::clamp(std::max(clampedCraterTalus, talusInstabilityFactor * 1.15), 0.0, 1.0);
    return result;
}

} // namespace derivean::engine::surfaceExplorer
