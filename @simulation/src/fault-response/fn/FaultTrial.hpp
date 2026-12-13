#pragma once

#include "fault-response/schema/FaultLoading.hpp"
#include "fault-response/schema/FaultResponse.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet::fault {

// Schultz (1994), Table 1, docs/credits.md. Use uniaxial extension with
// free transverse contraction. Assume the shear relaxation time in all modes.
[[nodiscard]] inline double normalModulusPascals(const SilicateStrength& strength) noexcept {
    return 2. * (1. + 0.25) * strength.shearModulusPascals;
}

[[nodiscard]] inline double shearStrain(const FaultResponse& response) noexcept {
    return std::hypot(response.elasticStrikeStrain, response.elasticVerticalStrain);
}

[[nodiscard]] inline double elapsedRelaxationTimes(const FaultLoading& loading) noexcept {
    return (loading.strength.shearModulusPascals / loading.strength.dynamicViscosityPascalSeconds) *
           loading.durationSeconds;
}

// Apply the linear Maxwell solution from Head et al. (2019), Table 1, via
// S08. One unit ramp supplies the common multiplier on strain increments.
// The old elastic strain survives a change of modulus without amplifying it.
[[nodiscard]] inline std::optional<FaultResponse> trialResponse(const FaultResponse& previous,
                                                                const FaultLoading& loading) noexcept {
    const auto ramp =
        trialShearStressPascals(loading.strength, 0., 1. / loading.durationSeconds, loading.durationSeconds);
    if (!ramp || !(*ramp > 0.)) {
        return {};
    }
    const double multiplier = *ramp / loading.strength.shearModulusPascals;
    const double retained = std::exp(-elapsedRelaxationTimes(loading));
    const auto strain = [&](double initial, double displacementMeters) {
        return std::fma(multiplier, displacementMeters / loading.sampleLengthMeters, retained * initial);
    };
    auto trial = previous;
    trial.elasticNormalStrain = strain(previous.elasticNormalStrain, loading.normalDisplacementMeters);
    trial.elasticStrikeStrain =
        strain(previous.elasticStrikeStrain, loading.strikeShearFactor * loading.strikeDisplacementMeters);
    trial.elasticVerticalStrain = strain(previous.elasticVerticalStrain, loading.verticalDisplacementMeters);
    if (!std::isfinite(trial.elasticNormalStrain) || !std::isfinite(trial.elasticStrikeStrain) ||
        !std::isfinite(trial.elasticVerticalStrain)) {
        return {};
    }
    return trial;
}

// All three trial components follow the same straight segment in strain
// space. At elapsed time t the fraction is (1-exp(-t/relaxationTime))
// divided by the same expression for the whole interval. Invert for time.
[[nodiscard]] inline double elapsedFraction(double segmentFraction, double relaxationTimes) noexcept {
    if (segmentFraction >= 1. || segmentFraction <= 0. || relaxationTimes == 0.) {
        return std::clamp(segmentFraction, 0., 1.);
    }
    return std::clamp(-std::log1p(segmentFraction * std::expm1(-relaxationTimes)) / relaxationTimes, 0., 1.);
}

[[nodiscard]] inline FaultResponse interpolateTrial(const FaultResponse& previous, const FaultResponse& trial,
                                                    double fraction) noexcept {
    auto response = previous;
    response.elasticNormalStrain = std::lerp(previous.elasticNormalStrain, trial.elasticNormalStrain, fraction);
    response.elasticStrikeStrain = std::lerp(previous.elasticStrikeStrain, trial.elasticStrikeStrain, fraction);
    response.elasticVerticalStrain = std::lerp(previous.elasticVerticalStrain, trial.elasticVerticalStrain, fraction);
    return response;
}

// First exit from a circle with linearly varying radius, given an outside
// endpoint. Squaring both sides gives a quadratic in the segment fraction.
// Rationalize the short root for loading close to the yield surface.
[[nodiscard]] inline double shearExitFraction(const FaultResponse& previous, const FaultResponse& trial,
                                              double initialLimitStrain, double finalLimitStrain) noexcept {
    const double strike = trial.elasticStrikeStrain - previous.elasticStrikeStrain;
    const double vertical = trial.elasticVerticalStrain - previous.elasticVerticalStrain;
    const double change = finalLimitStrain - initialLimitStrain;
    const double quadratic = strike * strike + vertical * vertical - change * change;
    const double linear =
        previous.elasticStrikeStrain * strike + previous.elasticVerticalStrain * vertical - initialLimitStrain * change;
    const double start = shearStrain(previous);
    const double reserve = std::max(0., initialLimitStrain - start) * (initialLimitStrain + start);
    if (reserve == 0. && linear >= 0.) {
        return 0.;
    }
    const double root = std::sqrt(std::max(0., linear * linear + quadratic * reserve));
    const double fraction = linear > 0. ? reserve / (root + linear) : (root - linear) / quadratic;
    return std::clamp(fraction, 0., 1.);
}

} // namespace derivean::simulation::planet::fault
