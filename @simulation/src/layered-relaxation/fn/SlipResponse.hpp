#pragma once

#include "layered-relaxation/fn/LayeredMode.hpp"
#include "layered-relaxation/schema/LayeredResponse.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Mean response of one whole wave before spatial discretization. The lid
// and substrate share the normal velocity but exert no tangential traction
// on each other (Ballmer et al., section 2, Agrusta et al., equation 11).
[[nodiscard]] inline std::optional<LayeredResponse> slipResponse(const LayeredMode& mode, double upperViscositySum,
                                                                 double basalViscositySum, double waveNumberPerMeter,
                                                                 double gravityTimeSeconds,
                                                                 double surfaceWeightPascalsPerMeter,
                                                                 double basalWeightPascalsPerMeter, double seconds) {
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    if (!positive(upperViscositySum) || !positive(basalViscositySum) || !positive(waveNumberPerMeter) ||
        !positive(gravityTimeSeconds) || !positive(surfaceWeightPascalsPerMeter) ||
        !(basalWeightPascalsPerMeter >= 0.) || !std::isfinite(basalWeightPascalsPerMeter) || !(seconds >= 0.) ||
        !std::isfinite(seconds) || !positive(mode.freeDenominator) || !positive(mode.freeUpper) ||
        !positive(mode.freeBasal)) {
        return {};
    }

    // Free film (Bertin et al., equations 3a,b) with diagonal P and
    // coupling A. Decay below the base adds r = basal/upper to the basal
    // diagonal of the inverse mobility (Eksinchol et al., Appendix A).
    // Use E = P-A directly even for a thin lid, where A grows as 6/(kD)^3.
    const double freeExcess = mode.freeUpper / mode.freeDenominator;
    const double freeCommon = mode.freeBasal / mode.freeDenominator;
    const double scale = std::max(upperViscositySum, basalViscositySum);
    const double upper = upperViscositySum / scale;
    const double basal = basalViscositySum / scale;
    const double resistance = upper + basal * (freeExcess + freeCommon);
    const double attenuation = upper / resistance;
    const double common = freeCommon * attenuation;
    const double basalExcess = freeExcess * attenuation;
    const double surfaceExcess = freeExcess * (1. + basal * freeCommon / resistance);
    const double determinant = freeExcess * (basalExcess + 2. * common);

    // Symmetric sqrt(K) F sqrt(K) in Pa/m. Both modes use the same
    // drag in Pa s/m, including the gravity time (Singla et al., eq. 1).
    const double surface = (surfaceExcess + common) * surfaceWeightPascalsPerMeter;
    const double base = (basalExcess + common) * basalWeightPascalsPerMeter;
    const double coupling = common * std::sqrt(surfaceWeightPascalsPerMeter) * std::sqrt(basalWeightPascalsPerMeter);
    const double gap = std::hypot(surface - base, 2. * coupling);
    const double fast = 0.5 * (surface + base + gap);
    const double drag = std::max(waveNumberPerMeter * upperViscositySum, gravityTimeSeconds * fast);
    if (!positive(determinant) || !positive(fast) || !positive(drag)) {
        return {};
    }
    const double correction = determinant / fast;
    const double basalCorrection = correction * surfaceWeightPascalsPerMeter;
    const double surfaceCorrection = correction * basalWeightPascalsPerMeter;
    const double slow = basalCorrection * basalWeightPascalsPerMeter;
    const double slowExponent = seconds * (slow / drag);
    const double span = seconds * (gap / drag);

    // Interpolate 1-exp(-x) on [s,s+span]. The slope multiplies F.
    // The remaining diagonal term uses mean(s)-slope, including s=0
    // for a weightless base and span=0 for coincident rates.
    double slope{}, remainder{};
    if (slowExponent < 0.25 && span < 0.25) {
        // Loss = 1 - mean(x). The first omitted term is x^13/14!.
        // Preserve the small correction when the basal excess is tiny.
        const auto loss = [](double exponent) {
            double coefficient{};
            for (int divisor = 13; divisor >= 2; --divisor) {
                coefficient = (1. - exponent * coefficient) * (1. / divisor);
            }
            return exponent * coefficient;
        };
        const double slowLoss = loss(slowExponent);
        const double spanLoss = loss(span);
        const double change = slowExponent * (1. - slowLoss);
        slope = (1. - change) * (1. - spanLoss);
        remainder = (change - slowLoss) + (1. - change) * spanLoss;
    } else {
        const auto mean = [](double exponent) {
            return exponent == 0. ? 1. : -std::expm1(-exponent) / exponent;
        };
        slope = std::exp(-slowExponent) * mean(span);
        remainder = mean(slowExponent) - slope;
    }
    const LayeredResponse response{
        .upperMetersPerPascalSecond = (slope * surfaceExcess + remainder * surfaceCorrection) / drag,
        .basalMetersPerPascalSecond = (slope * basalExcess + remainder * basalCorrection) / drag,
        .commonMetersPerPascalSecond = slope * common / drag};
    if (!positive(response.upperMetersPerPascalSecond) || !positive(response.basalMetersPerPascalSecond) ||
        !(response.commonMetersPerPascalSecond >= 0.) || !std::isfinite(response.commonMetersPerPascalSecond)) {
        return {};
    }
    return response;
}

} // namespace derivean::simulation::planet
