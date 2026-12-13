#pragma once

#include "mantle-circulation/schema/CirculationBalance.hpp"
#include "mantle-circulation/schema/CirculationLeg.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::simulation::planet {

// Bower, Sanan & Wolf (2018), equations 5–8. Rewrite the limiting parcel
// speeds for buoyant acceleration b as b = 18 nu u / l² or b = 16 u² / l.
// Our closure sums the two resisting forces per volume along a tube with
// u = Q / A. Both half-legs carry the same Q, so their pressure losses add.
[[nodiscard]] inline CirculationLeg circulationLeg(const MantleResponse& first, const MantleResponse& second,
                                                   double firstLengthMeters, double secondLengthMeters,
                                                   double areaSquareMeters, double shearLengthMeters,
                                                   double buoyancyHeadPascals) noexcept {
    const double viscosityIntegral = first.dynamicViscosityPascalSeconds * firstLengthMeters +
                                     second.dynamicViscosityPascalSeconds * secondLengthMeters;
    const double columnMassPerSquareMeter = first.densityKilogramsPerCubicMeter * firstLengthMeters +
                                            second.densityKilogramsPerCubicMeter * secondLengthMeters;
    const double volumeCubicMeters = areaSquareMeters * shearLengthMeters;
    return {buoyancyHeadPascals, 18. * viscosityIntegral / (volumeCubicMeters * shearLengthMeters),
            16. * columnMassPerSquareMeter / (volumeCubicMeters * areaSquareMeters)};
}

// Incompressibility and dynamic pressure balance after Foley & Becker (2009),
// section 2.1, equations 1–2. Each tube has its own pressure, with one common
// volume rate and a periodic pressure condition. There is no global Stokes solve.
[[nodiscard]] inline std::optional<CirculationBalance> balanceCirculation(
    const std::array<CirculationLeg, 4>& legs) noexcept {
    double drivingPascals = 0.;
    double viscous = 0.;
    double inertial = 0.;
    double pressureScale = 0.;
    for (const auto& leg : legs) {
        if (!(leg.viscousPascalsPerVolumeRate > 0. && leg.inertialPascalsPerSquaredVolumeRate > 0.)) {
            return {};
        }
        drivingPascals += leg.buoyancyHeadPascals;
        pressureScale = std::max(pressureScale, std::abs(leg.buoyancyHeadPascals));
        viscous += leg.viscousPascalsPerVolumeRate;
        inertial += leg.inertialPascalsPerSquaredVolumeRate;
    }
    // Solve R Q + K Q |Q| = sum H. Rationalization preserves slow creep
    // even when subtracting R from the square root would give exactly zero.
    const double denominator =
        0.5 * viscous + std::sqrt(0.25 * viscous * viscous + inertial * std::abs(drivingPascals));
    if (!(denominator > 0.) || !std::isfinite(denominator)) {
        return {};
    }
    const double rate = drivingPascals / denominator;
    CirculationBalance result{rate, denominator};
    for (std::size_t index = 0; index < legs.size(); ++index) {
        const auto& leg = legs[index];
        const double loss =
            rate * (leg.viscousPascalsPerVolumeRate + leg.inertialPascalsPerSquaredVolumeRate * std::abs(rate));
        result.pressurePascals[index + 1] = result.pressurePascals[index] + leg.buoyancyHeadPascals - loss;
    }
    // Four additions, the quadratic root and a second pass over the losses.
    // Scale roundoff by a leg head, including when opposing heads almost cancel.
    const double returnPressure = result.pressurePascals.back();
    if (!std::isfinite(returnPressure) ||
        std::abs(returnPressure) > 32. * std::numeric_limits<double>::epsilon() * pressureScale) {
        return {};
    }
    return result;
}

} // namespace derivean::simulation::planet
