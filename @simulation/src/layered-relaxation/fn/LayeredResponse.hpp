#pragma once

#include "layered-relaxation/fn/LayeredMode.hpp"
#include "layered-relaxation/schema/LayeredResponse.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

namespace derivean::simulation::planet {

// One Fourier mode, two conjugate pressures (Bertin et al., Appendix B,
// equations B5-B8, with the half-space and loads of the relief contract).
[[nodiscard]] inline std::optional<LayeredResponse> layeredResponse(const LayeredMode& mode, double upperViscositySum,
                                                                    double basalViscositySum, double waveNumberPerMeter,
                                                                    double gravityTimeSeconds,
                                                                    double surfaceWeightPascalsPerMeter,
                                                                    double basalWeightPascalsPerMeter, double seconds,
                                                                    double connectedFraction = 1.) {
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    if (!positive(upperViscositySum) || !positive(basalViscositySum) || !positive(waveNumberPerMeter) ||
        !positive(gravityTimeSeconds) || !positive(surfaceWeightPascalsPerMeter) ||
        !(basalWeightPascalsPerMeter >= 0.) || !std::isfinite(basalWeightPascalsPerMeter) || !(seconds >= 0.) ||
        !std::isfinite(seconds) || !(connectedFraction >= 0. && connectedFraction <= 1.) ||
        !positive(mode.freeDenominator) || !positive(mode.mixedDenominator)) {
        return {};
    }

    // Normalize before squaring either viscosity. Evaluate the excesses
    // Fhh - Fhb and Fbb - Fhb as positive sums even under opposing loads.
    const double scale = std::max(upperViscositySum, basalViscositySum);
    const double upper = upperViscositySum / scale;
    const double basal = basalViscositySum / scale;
    const double mixed = upper * basal;
    const double denominator =
        mode.freeDenominator * upper * upper + mode.mixedDenominator * mixed + mode.rigidDenominator * basal * basal;
    const double freeExcess = mode.freeUpper * upper * upper;
    const double surfaceExcess = (freeExcess + mode.mixedUpper * mixed + mode.rigidUpper * basal * basal) / denominator;
    const double connectedExcess = (freeExcess + mode.mixedBasalExcess * mixed) / denominator;
    const double common = (mode.freeBasal * upper + mode.mixedBasal * basal) * upper / denominator;
    if (!positive(surfaceExcess) || !positive(connectedExcess) || !positive(common)) {
        return {};
    }

    // Game approximation: the open fraction of the wall admits only
    // motion in the ratio Fhb/Fhh of the surface-driven solution. Sum
    // the two portions in parallel before evolving either interface.
    // Evaluate the basal diagonal directly when its excess is negative.
    const double surfaceMobility = surfaceExcess + common;
    const double openFraction = 1. - connectedFraction;
    const double basalMobility =
        connectedFraction * (common + connectedExcess) + openFraction * common * (common / surfaceMobility);
    // In a thin lid over melt the two excesses nearly coincide. At half
    // connection the interpolation cancels their leading terms. Expand
    // Fhh - Fbb directly using the difference of the two numerators.
    double basalExcess = connectedExcess;
    if (connectedFraction == 0.) {
        basalExcess = -common * (surfaceExcess / surfaceMobility);
    } else if (connectedFraction < 1.) {
        const double difference = (mode.freeDenominator * mixed + mode.rigidUpper * basal * basal) / denominator;
        const double residual = (connectedFraction - openFraction) * connectedExcess - openFraction * difference;
        basalExcess = (connectedFraction * connectedExcess * surfaceExcess + common * residual) / surfaceMobility;
    }
    const double determinant =
        connectedFraction * (surfaceExcess * connectedExcess + common * (surfaceExcess + connectedExcess));

    // Eigenvalues of F K in Pa/m via the symmetric sqrt(K) F sqrt(K).
    // Both modes share one drag in Pa s/m. The gravity-wave timescale
    // bounds the faster rate in melt (Singla et al., equation 1).
    const double surface = surfaceMobility * surfaceWeightPascalsPerMeter;
    const double base = basalMobility * basalWeightPascalsPerMeter;
    // Rank one has eigenvalues trace and zero.
    const double gap = determinant == 0. || basalWeightPascalsPerMeter == 0.
                           ? surface + base
                           : std::hypot(surface - base, 2. * common * std::sqrt(surfaceWeightPascalsPerMeter) *
                                                            std::sqrt(basalWeightPascalsPerMeter));
    const double fast = 0.5 * (surface + base + gap);
    const double drag = std::max(waveNumberPerMeter * upperViscositySum, gravityTimeSeconds * fast);
    if (!positive(fast) || !std::isfinite(determinant) || !positive(drag)) {
        return {};
    }
    const double correction = determinant / fast;
    const double basalCorrection = correction * surfaceWeightPascalsPerMeter;
    const double surfaceCorrection = correction * basalWeightPascalsPerMeter;
    const double slow = basalCorrection * basalWeightPascalsPerMeter;

    // One of two aligned walls, capped at 1/16 per eigenmode for the
    // checkerboard and angular metric. Above the cap on both modes the
    // response is exactly diagonal in interface coordinates.
    constexpr double cap = 1. / 16.;
    const double cutoff = -std::log1p(-2. * cap);
    const double slowExponent = seconds * (slow / drag);
    LayeredResponse response;
    if (slowExponent >= cutoff) {
        response.upperMetersPerPascalSecond = cap / seconds / surfaceWeightPascalsPerMeter;
        response.basalMetersPerPascalSecond = cap / seconds / basalWeightPascalsPerMeter;
    } else {
        // Loss = 1 - (1 - exp(-x))/x on [0, log(8/7)]. The alternating
        // series avoids cancellation at short steps. Remainder <= x^11/12!.
        const auto loss = [](double exponent) {
            constexpr auto coefficients = [] {
                std::array<double, 10> terms{};
                double reciprocalFactorial = 1.;
                for (std::size_t index = 0; index < terms.size(); ++index) {
                    reciprocalFactorial /= static_cast<double>(index + 2);
                    terms[terms.size() - index - 1] = reciprocalFactorial;
                }
                return terms;
            }();
            double value{};
            for (double coefficient : coefficients) {
                value = coefficient - exponent * value;
            }
            return exponent * value;
        };
        // Interpolate g(x) = min(1 - exp(-x), 2 * cap) between the two
        // exponents. With slow exponent s and separation d, the slope
        // before clipping is exp(-s) * (1 - loss(d)). The diagonal
        // correction uses g(s)/s - slope, expanded below to retain the
        // first-order term even when s or d vanishes.
        const double span = seconds * (gap / drag);
        const double slowLoss = slowExponent == 0. ? 0. : loss(slowExponent);
        const double slowChange = slowExponent * (1. - slowLoss);
        double slope{}, remainder{};
        if (span > cutoff - slowExponent) {
            slope = (slowExponent == 0. ? 2. * cap : (1. - 2. * cap) * std::expm1(cutoff - slowExponent)) / span;
            remainder = 1. - slowLoss - slope;
        } else {
            const double spanLoss = loss(span);
            slope = (1. - slowChange) * (1. - spanLoss);
            remainder = (slowChange - slowLoss) + (1. - slowChange) * spanLoss;
        }
        const double factor = 0.5 / drag;
        response.upperMetersPerPascalSecond = factor * (slope * surfaceExcess + remainder * surfaceCorrection);
        response.basalMetersPerPascalSecond = factor * (slope * basalExcess + remainder * basalCorrection);
        response.commonMetersPerPascalSecond = factor * (slope * common);
    }
    if (!positive(response.upperMetersPerPascalSecond + response.basalMetersPerPascalSecond) ||
        !positive(response.upperMetersPerPascalSecond + response.commonMetersPerPascalSecond) ||
        !(response.commonMetersPerPascalSecond >= 0.)) {
        return {};
    }
    return response;
}

} // namespace derivean::simulation::planet
