#pragma once

#include "rheology/schema/SilicateLoad.hpp"
#include "rheology/schema/SilicateResponse.hpp"

#include <cmath>

namespace derivean::simulation::rheology {

// Truby et al. (2015), section 4(c) before equation 4.1. Rigid particles
// concentrate the shear in the carrier. Use its rate and the largest
// bubble radius in equations 2.2–2.3. Equation 4.2 bounds the departure
// from the low-capillarity limit to 5%.
[[nodiscard]] inline bool withinLowCapillarity(const SilicateLoad& load, double liquidViscosityPascalSeconds,
                                               double relativeBubbleFraction, double freePackingFraction,
                                               double rateMagnitudePerSecond) noexcept {
    if (relativeBubbleFraction == 0. || rateMagnitudePerSecond == 0.) {
        return true;
    }
    if (!load.bubbleRadiusMeters || !load.surfaceTensionNewtonsPerMeter) {
        return false;
    }
    const double capillaryNumber = liquidViscosityPascalSeconds * *load.bubbleRadiusMeters * rateMagnitudePerSecond /
                                   (*load.surfaceTensionNewtonsPerMeter * freePackingFraction);
    const double denominator = .95 - std::pow(1. - relativeBubbleFraction, 8. / 3.);
    return denominator <= 0. || capillaryNumber < std::sqrt(5. / (144. * denominator));
}

// Smooth or rough equant grains in suspended flow. The laboratory data do
// not constrain a load-bearing crystal network or high-capillarity foams.
inline void evaluateSuspension(const SilicateLoad& load, SilicateResponse& response) noexcept {
    if (!response.liquidViscosityPascalSeconds || load.crystalVolumeFraction > .5) {
        return;
    }
    const double liquidViscosity = *response.liquidViscosityPascalSeconds;
    const double maximumPacking = load.crystalSurface == EquantCrystalSurface::Smooth ? .66 : .55;
    const double packing = load.crystalVolumeFraction / maximumPacking;
    // Truby et al. equations 2.9–2.14 and 3.2–3.4, table 1.
    const double relativeBubbles = load.bubbleVolumeFraction / (1. - load.crystalVolumeFraction);
    if (packing > .8 || relativeBubbles > .30) {
        return;
    }
    const double freePacking = 1. - packing;
    const double referenceViscosity = liquidViscosity / ((1. - relativeBubbles) * freePacking * freePacking);
    if (!std::isfinite(referenceViscosity)) {
        return;
    }
    constexpr double characteristicTimeSeconds = 1.;
    // Equations 3.9 and 6.1–6.2. The flow index uses bubbles relative to
    // the carrier, but its empirical limit uses both suspended volumes.
    const double exponent = -.2 * packing * packing * packing * packing - .334 * relativeBubbles;
    const bool withinFlowMeasurements = load.crystalVolumeFraction + load.bubbleVolumeFraction <= .5;
    if (load.crystalVolumeFraction == 0. && relativeBubbles == 0.) {
        response.effectiveViscosityPascalSeconds = liquidViscosity;
    } else if (withinLowCapillarity(load, liquidViscosity, relativeBubbles, freePacking,
                                    1. / characteristicTimeSeconds)) {
        response.suspensionReferenceViscosityPascalSeconds = referenceViscosity;
        if (withinFlowMeasurements) {
            response.suspensionFlowIndex = 1. + exponent;
        }
    }
    if (!load.shearRatePerSecond || !withinFlowMeasurements) {
        return;
    }

    const double rate = *load.shearRatePerSecond;
    const double magnitude = std::abs(rate);
    if (!withinLowCapillarity(load, liquidViscosity, relativeBubbles, freePacking, magnitude)) {
        return;
    }
    // With shear thinning, stress tends to zero but apparent viscosity
    // has no finite zero-rate limit. Never replace zero by a small rate.
    if (magnitude == 0. && exponent < 0.) {
        response.shearStressPascals = 0.;
        return;
    }
    const double viscosity = exponent == 0.
                                 ? referenceViscosity
                                 : referenceViscosity * std::pow(magnitude * characteristicTimeSeconds, exponent);
    if (viscosity > 0. && std::isfinite(viscosity)) {
        response.effectiveViscosityPascalSeconds = viscosity;
        const double stress = viscosity * rate;
        if (std::isfinite(stress)) {
            response.shearStressPascals = stress;
        }
    }
}

} // namespace derivean::simulation::rheology
