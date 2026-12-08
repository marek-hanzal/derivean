#pragma once

static const float kRadiativePi = 3.14159265358979323846;

// Shifted cooling antiderivative parameterized in normalized excess eta = (T - T_eq) / T_eq > 0
// (Gradshteyn & Ryzhik 2014, §2.143; Abramowitz & Stegun 1964; Sterbenz 1974; #109, #133):
//   Psi_cool(1 + eta) = integral_{1+eta}^{inf} ds / (s^4 - 1)
//                     = 1/4 ln((2 + eta) / eta) - pi/8 + 1/2 atan(eta / (2 + eta))
// For eta >= 1 (u = 1 + eta >= 2), uses the 6-term odd-(4m+3) power series in x = 1/(1 + eta)
// with relative truncation error <= 6.9e-9 (< 0.06 FP32 ULP) and zero cancellation against pi/4.
float evaluateCoolingRadiativeAntiderivativeGpu(float normalizedExcessAboveEquilibrium) {
    const float clampedExcess = max(normalizedExcessAboveEquilibrium, 1.0e-30);
    if (clampedExcess >= 1.0) {
        const float inverseNormalizedTemperature = 1.0 / (1.0 + clampedExcess);
        const float inverseSquared = inverseNormalizedTemperature * inverseNormalizedTemperature;
        const float inverseFourth = inverseSquared * inverseSquared;
        return (inverseNormalizedTemperature * inverseSquared) * (
            (1.0 / 3.0) + inverseFourth * (
                (1.0 / 7.0) + inverseFourth * (
                    (1.0 / 11.0) + inverseFourth * (
                        (1.0 / 15.0) + inverseFourth * (
                            (1.0 / 19.0) + inverseFourth * (1.0 / 23.0)
                        )
                    )
                )
            )
        );
    }
    const float twoPlusExcess = 2.0 + clampedExcess;
    return 0.25 * log(twoPlusExcess / clampedExcess) -
           0.125 * kRadiativePi +
           0.5 * atan(clampedExcess / twoPlusExcess);
}

// Warming antiderivative parameterized in normalized deficit delta = (T_eq - T) / T_eq in (0, 1]
// (Gradshteyn & Ryzhik 2014, §2.143; Sterbenz 1974; #133):
//   Psi_warm(1 - delta) = integral_{0}^{1-delta} ds / (1 - s^4)
//                       = 1/4 ln((2 - delta) / delta) + pi/8 - 1/2 atan(delta / (2 - delta))
float evaluateWarmingRadiativeAntiderivativeGpu(float normalizedDeficitBelowEquilibrium) {
    const float clampedDeficit = clamp(normalizedDeficitBelowEquilibrium, 1.0e-30, 1.0);
    if (clampedDeficit >= 0.5) {
        const float normalizedTemperature = 1.0 - clampedDeficit;
        return 0.25 * log((1.0 + normalizedTemperature) / clampedDeficit) +
               0.5 * atan(normalizedTemperature);
    }
    const float twoMinusDeficit = 2.0 - clampedDeficit;
    return 0.25 * log(twoMinusDeficit / clampedDeficit) +
           0.125 * kRadiativePi -
           0.5 * atan(clampedDeficit / twoMinusDeficit);
}
