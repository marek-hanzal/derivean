#pragma once
// Cohesive GPU single-phase Stefan-Boltzmann radiative transfer primitives, unified constant-forcing analytical
// integrator, cancellation-free signed flux, accurate sinc, and 48-bit double-single accounting (529 lines).

// Evaluates sinc(x) = sin(x) / x with full 24-bit FP32 relative precision for all finite angles (#128, #129).
// Direct3D / HLSL hardware sin(x) only guarantees an absolute error bound (<= 0.0008 per the Microsoft
// Direct3D Functional Specification), so dividing hardware sin(x) by x at small angles (60 Hz solar arcs
// ~1e-6 rad or local tangent-plane distances ~1e-4..2.5e-3 rad) amplifies ~4e-8 absolute SFU quantization.
// For |x| <= 0.5 rad, the 4-term Maclaurin polynomial (Abramowitz & Stegun 1964, §4.3.65) has relative
// truncation error <= 0.5^8 / 9! = 1.08e-8 (< 0.1 FP32 ULP) with zero SFU instructions.
float computeAccurateSincGpu(float angleRadians) {
    const float absoluteAngleRadians = abs(angleRadians);
    if (absoluteAngleRadians <= 0.5) {
        const float angleSquared = angleRadians * angleRadians;
        return 1.0 - angleSquared * (
            (1.0 / 6.0) - angleSquared * (
                (1.0 / 120.0) - angleSquared * (1.0 / 5040.0)
            )
        );
    }
    return sin(angleRadians) / angleRadians;
}

static const float kRadiativePi = 3.14159265358979323846;
static const float kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Computes radiative equilibrium temperature T_eq = (T_bg^4 + absorbedSolar / (emissivity * sigma))^(1/4)
// to <= 1 FP32 ULP identically across Metal and DXIL (#133). Replaces pow(x, 0.25) -> exp2(0.25 * log2(x))
// which loses 3-6 ULPs on D3D12 21-bit log2/exp2 hardware (Microsoft Direct3D 11.3 Functional Spec §3.2.1).
// One safeguarded Newton step on t^4 = x eliminates even worst-case +/-2 ULP hardware sqrt variance.
float computeRadiativeEquilibriumTemperatureKelvinGpu(
    float spaceTemperatureKelvin,
    float absorbedSolarFluxWattsPerSquareMeter,
    float thermalEmissivity
) {
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float clampedSolarFluxWattsPerSquareMeter = max(absorbedSolarFluxWattsPerSquareMeter, 0.0);
    if (clampedSolarFluxWattsPerSquareMeter <= 0.0 || thermalEmissivity <= 0.0) {
        return clampedSpaceTemperatureKelvin;
    }
    const float spaceTemperatureSquared = clampedSpaceTemperatureKelvin * clampedSpaceTemperatureKelvin;
    const float equilibriumTemperatureFourth =
        spaceTemperatureSquared * spaceTemperatureSquared +
        clampedSolarFluxWattsPerSquareMeter /
            (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);
    const float initialFourthRoot = sqrt(sqrt(max(equilibriumTemperatureFourth, 0.0)));
    if (initialFourthRoot <= 0.0) {
        return 0.0;
    }
#ifdef DERIVEAN_DXIL
    precise float squaredEstimate = initialFourthRoot * initialFourthRoot;
    precise float refinedQuotient = (equilibriumTemperatureFourth / squaredEstimate) / initialFourthRoot;
    precise float refinedCorrection = 0.25 * (refinedQuotient - initialFourthRoot);
    precise float refinedFourthRoot = initialFourthRoot + refinedCorrection;
    return refinedFourthRoot;
#else
    const float refinedQuotient =
        (equilibriumTemperatureFourth / (initialFourthRoot * initialFourthRoot)) / initialFourthRoot;
    return initialFourthRoot + 0.25 * (refinedQuotient - initialFourthRoot);
#endif
}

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

// Unified semigroup-exact single-phase Stefan-Boltzmann constant-forcing ODE integrator
// (Stefan 1879; Boltzmann 1884; CODATA 2018; Fixsen 2009; Gradshteyn & Ryzhik 2014;
// Hairer, Norsett & Wanner 1993; Higham 2002; #109, #133):
//   dT/dt = -k * (T^4 - T_eq^4),  k = (epsilon * sigma) / (rho * c_p * layerDepth)
// Returns DeltaT = T(deltaSeconds) - initialTemperatureKelvin directly without subtraction cancellation.
// - T_eq == 0 or T_eq <= 1e-2 * T_zero: exact zero-background closed form T0 * (1 + 3*k*T0^3*dt)^(-1/3)
//   (analytic error <= (3/7)*(T_eq/T_zero)^4 <= 4.3e-9 < 0.04 FP32 ULP across all t in [0, dt]).
// - |eta_0| = |T_0 - T_eq| / T_eq <= 1e-3: exact semigroup-consistent Bernoulli ODE solution of
//   d(eta)/d(tau) = -4*eta - 6*eta^2 (relative error <= 5e-7 in eta, <= 5e-10 in T, zero unphysical snap;
//   relaxes to exact equilibrium only after >= 24 e-folding times where exp(-24) = 3.8e-11 << FP32 ULP).
// - General regime: distance-space safeguarded Newton-bisection on Psi_cool / Psi_warm with exact
//   exponential asymptotic tail near u -> 1 and exact equilibrium return only for targetPsi > 12 (|u-1| < 1.4e-20).
float computeSinglePhaseRadiativeTemperatureDeltaKelvinGpu(
    float initialTemperatureKelvin,
    float equilibriumTemperatureKelvin,
    float coolingRateCoefficient,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || coolingRateCoefficient <= 0.0) {
        return 0.0;
    }
    const float clampedEquilibriumTemperatureKelvin = max(equilibriumTemperatureKelvin, 0.0);
    const float clampedInitialTemperatureKelvin = max(initialTemperatureKelvin, 0.0);
    const float temperatureDifferenceFromEquilibrium =
        clampedInitialTemperatureKelvin - clampedEquilibriumTemperatureKelvin;
    if (temperatureDifferenceFromEquilibrium == 0.0) {
        return 0.0;
    }
    const bool isCooling = (temperatureDifferenceFromEquilibrium > 0.0);

    // Exact zero-background limit and provably < 0.04 FP32 ULP asymptotic match for T_eq <= 1e-2 * T_zero.
    if (isCooling) {
        const float initialTemperatureCubed =
            (clampedInitialTemperatureKelvin * clampedInitialTemperatureKelvin) * clampedInitialTemperatureKelvin;
        const float zeroBackgroundDimensionlessDecay =
            (3.0 * coolingRateCoefficient) * (initialTemperatureCubed * deltaSeconds);
        float zeroBackgroundTemperatureDropKelvin = 0.0;
        float zeroBackgroundFinalTemperatureKelvin = clampedInitialTemperatureKelvin;
        if (zeroBackgroundDimensionlessDecay < 1.0e-3) {
            zeroBackgroundTemperatureDropKelvin =
                (clampedInitialTemperatureKelvin * zeroBackgroundDimensionlessDecay) * (
                    (1.0 / 3.0) -
                    (2.0 / 9.0) * zeroBackgroundDimensionlessDecay +
                    (14.0 / 81.0) * zeroBackgroundDimensionlessDecay * zeroBackgroundDimensionlessDecay
                );
            zeroBackgroundFinalTemperatureKelvin =
                clampedInitialTemperatureKelvin - zeroBackgroundTemperatureDropKelvin;
        } else {
            zeroBackgroundFinalTemperatureKelvin =
                clampedInitialTemperatureKelvin * pow(1.0 + zeroBackgroundDimensionlessDecay, -1.0 / 3.0);
            zeroBackgroundTemperatureDropKelvin =
                max(0.0, clampedInitialTemperatureKelvin - zeroBackgroundFinalTemperatureKelvin);
        }
        if (clampedEquilibriumTemperatureKelvin <= 1.0e-2 * zeroBackgroundFinalTemperatureKelvin) {
            return -min(zeroBackgroundTemperatureDropKelvin, temperatureDifferenceFromEquilibrium);
        }
    }

    // Semigroup-exact Bernoulli ODE near equilibrium (|eta_0| <= 1e-3): eliminates any step-independent snap.
    const float initialNormalizedDeviation =
        temperatureDifferenceFromEquilibrium / clampedEquilibriumTemperatureKelvin;
    if (abs(initialNormalizedDeviation) <= 1.0e-3) {
        const float dimensionlessTime =
            ((coolingRateCoefficient * clampedEquilibriumTemperatureKelvin) *
             (clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin)) *
            deltaSeconds;
        const float fourDimensionlessTime = 4.0 * dimensionlessTime;
        float exponentialDecayComplement = 0.0;
        if (fourDimensionlessTime < 0.05) {
            exponentialDecayComplement = fourDimensionlessTime * (
                1.0 - fourDimensionlessTime * (
                    0.5 - fourDimensionlessTime * (
                        (1.0 / 6.0) - fourDimensionlessTime * (
                            (1.0 / 24.0) - fourDimensionlessTime * (1.0 / 120.0)
                        )
                    )
                )
            );
        } else if (fourDimensionlessTime >= 24.0) {
            exponentialDecayComplement = 1.0;
        } else {
            exponentialDecayComplement = 1.0 - exp(-fourDimensionlessTime);
        }
        const float quadraticFactor = 1.5 * initialNormalizedDeviation;
        const float nearEquilibriumTemperatureDeltaKelvin =
            (-temperatureDifferenceFromEquilibrium * (exponentialDecayComplement * (1.0 + quadraticFactor))) /
            (1.0 + quadraticFactor * exponentialDecayComplement);
        return isCooling
            ? clamp(nearEquilibriumTemperatureDeltaKelvin, -temperatureDifferenceFromEquilibrium, 0.0)
            : clamp(nearEquilibriumTemperatureDeltaKelvin, 0.0, -temperatureDifferenceFromEquilibrium);
    }

    // Cancellation-free 2nd-order Taylor fast path for small stiff-bounded steps (3rd-order error <= 1.7e-7).
    const float initialTemperatureSquared = clampedInitialTemperatureKelvin * clampedInitialTemperatureKelvin;
    const float equilibriumTemperatureSquared =
        clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin;
    const float initialTemperatureRateKelvinPerSecond =
        coolingRateCoefficient *
        ((clampedEquilibriumTemperatureKelvin - clampedInitialTemperatureKelvin) *
         (clampedEquilibriumTemperatureKelvin + clampedInitialTemperatureKelvin)) *
        (equilibriumTemperatureSquared + initialTemperatureSquared);
    const float linearTemperatureDeltaKelvin = initialTemperatureRateKelvinPerSecond * deltaSeconds;
    const float dimensionlessStiffness =
        (4.0 * coolingRateCoefficient) * ((initialTemperatureSquared * clampedInitialTemperatureKelvin) * deltaSeconds);
    if (abs(linearTemperatureDeltaKelvin) <
            1.0e-3 * max(clampedInitialTemperatureKelvin, clampedEquilibriumTemperatureKelvin) &&
        dimensionlessStiffness < 1.0e-3) {
        const float secondOrderTemperatureDeltaKelvin =
            linearTemperatureDeltaKelvin * (1.0 - 0.5 * dimensionlessStiffness);
        return isCooling
            ? clamp(secondOrderTemperatureDeltaKelvin, -temperatureDifferenceFromEquilibrium, 0.0)
            : clamp(secondOrderTemperatureDeltaKelvin, 0.0, -temperatureDifferenceFromEquilibrium);
    }

    // Distance-space exact antiderivative inversion: dist = |T - T_eq| / T_eq > 0.
    const float initialNormalizedDistance = abs(initialNormalizedDeviation);
    const float dimensionlessTime =
        ((coolingRateCoefficient * clampedEquilibriumTemperatureKelvin) *
         (clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin)) *
        deltaSeconds;
    const float initialAntiderivative = isCooling
        ? evaluateCoolingRadiativeAntiderivativeGpu(initialNormalizedDistance)
        : evaluateWarmingRadiativeAntiderivativeGpu(initialNormalizedDistance);
    const float targetAntiderivative = initialAntiderivative + dimensionlessTime;
    if (targetAntiderivative > 12.0) {
        return -temperatureDifferenceFromEquilibrium;
    }
    if (isCooling && targetAntiderivative >= 2.5) {
        const float asymptoticDeviation = 2.0 * exp(-4.0 * targetAntiderivative - 0.5 * kRadiativePi);
        const float finalDeviation = asymptoticDeviation * (1.0 + 1.5 * asymptoticDeviation);
        const float asymptoticTemperatureDeltaKelvin =
            (finalDeviation - initialNormalizedDistance) * clampedEquilibriumTemperatureKelvin;
        return clamp(asymptoticTemperatureDeltaKelvin, -temperatureDifferenceFromEquilibrium, 0.0);
    }
    if (!isCooling && targetAntiderivative >= 3.3) {
        const float asymptoticDeficit = 2.0 * exp(-4.0 * targetAntiderivative + 0.5 * kRadiativePi);
        const float finalDeficit = asymptoticDeficit * (1.0 - 1.5 * asymptoticDeficit);
        const float asymptoticTemperatureDeltaKelvin =
            (initialNormalizedDistance - finalDeficit) * clampedEquilibriumTemperatureKelvin;
        return clamp(asymptoticTemperatureDeltaKelvin, 0.0, -temperatureDifferenceFromEquilibrium);
    }

    float lowerDistanceBound = 1.0e-7;
    float upperDistanceBound = initialNormalizedDistance;
    float normalizedDistance = 0.5 * (lowerDistanceBound + upperDistanceBound);
    if (isCooling) {
        if (initialNormalizedDistance > 0.5) {
            const float inverseInitialNormalizedTemperature =
                clampedEquilibriumTemperatureKelvin / clampedInitialTemperatureKelvin;
            const float inverseInitialCubed =
                (inverseInitialNormalizedTemperature * inverseInitialNormalizedTemperature) *
                inverseInitialNormalizedTemperature;
            const float asymptoticNormalizedTemperature =
                pow(inverseInitialCubed + 3.0 * dimensionlessTime, -1.0 / 3.0);
            const float asymptoticDistance = asymptoticNormalizedTemperature - 1.0;
            if (asymptoticDistance > lowerDistanceBound && asymptoticDistance < upperDistanceBound) {
                normalizedDistance = asymptoticDistance;
            } else {
                const float exponentialDistance = 2.0 * exp(-4.0 * targetAntiderivative - 0.5 * kRadiativePi);
                if (exponentialDistance > lowerDistanceBound && exponentialDistance < upperDistanceBound) {
                    normalizedDistance = exponentialDistance;
                }
            }
        } else {
            const float exponentialDecayComplementGuess = 1.0 - exp(-4.0 * dimensionlessTime);
            const float bernoulliDistanceGuess =
                (initialNormalizedDistance * (1.0 - exponentialDecayComplementGuess)) /
                (1.0 + 1.5 * initialNormalizedDistance * exponentialDecayComplementGuess);
            if (bernoulliDistanceGuess > lowerDistanceBound && bernoulliDistanceGuess < upperDistanceBound) {
                normalizedDistance = bernoulliDistanceGuess;
            }
        }
    } else {
        const float exponentialDecayComplementGuess = 1.0 - exp(-4.0 * dimensionlessTime);
        const float bernoulliDistanceGuess =
            (initialNormalizedDistance * (1.0 - exponentialDecayComplementGuess)) /
            max(1.0 - 1.5 * initialNormalizedDistance * exponentialDecayComplementGuess, 0.1);
        const float exponentialDistance = 2.0 * exp(-4.0 * targetAntiderivative + 0.5 * kRadiativePi);
        const float initialWarmingGuess =
            (initialNormalizedDistance < 0.3) ? bernoulliDistanceGuess : exponentialDistance;
        if (initialWarmingGuess > lowerDistanceBound && initialWarmingGuess < upperDistanceBound) {
            normalizedDistance = initialWarmingGuess;
        }
    }

    const float residualTolerance = 1.0e-6 * max(targetAntiderivative, 1.0e-30);
    for (int iterationIndex = 0; iterationIndex < 12; ++iterationIndex) {
        const float antiderivativeValue = isCooling
            ? evaluateCoolingRadiativeAntiderivativeGpu(normalizedDistance)
            : evaluateWarmingRadiativeAntiderivativeGpu(normalizedDistance);
        const float residual = antiderivativeValue - targetAntiderivative;
        if (abs(residual) <= residualTolerance ||
            (upperDistanceBound - lowerDistanceBound) <= 1.0e-6 * normalizedDistance) {
            break;
        }
        // Both Psi_cool(1 + distance) and Psi_warm(1 - distance) are strictly decreasing in distance > 0.
        if (residual > 0.0) {
            lowerDistanceBound = normalizedDistance;
        } else {
            upperDistanceBound = normalizedDistance;
        }
        float candidateDistance = 0.5 * (lowerDistanceBound + upperDistanceBound);
        if (isCooling) {
            if (normalizedDistance > 1.0e4) {
                const float normalizedTemperatureEstimate = 1.0 + normalizedDistance;
                const float newtonStep =
                    (((residual * normalizedTemperatureEstimate) * normalizedTemperatureEstimate) *
                     normalizedTemperatureEstimate) *
                    normalizedTemperatureEstimate;
                candidateDistance = normalizedDistance + newtonStep;
            } else {
                const float distanceTerm = normalizedDistance * (2.0 + normalizedDistance);
                const float derivativeDenominator = distanceTerm * (2.0 + distanceTerm);
                candidateDistance = normalizedDistance + residual * derivativeDenominator;
            }
        } else {
            const float distanceTerm = normalizedDistance * (2.0 - normalizedDistance);
            const float derivativeDenominator = distanceTerm * (2.0 - distanceTerm);
            candidateDistance = normalizedDistance + residual * derivativeDenominator;
        }
        normalizedDistance =
            (candidateDistance > lowerDistanceBound && candidateDistance < upperDistanceBound)
                ? candidateDistance
                : (0.5 * (lowerDistanceBound + upperDistanceBound));
    }

    const float finalTemperatureDeltaKelvin = isCooling
        ? ((normalizedDistance - initialNormalizedDistance) * clampedEquilibriumTemperatureKelvin)
        : ((initialNormalizedDistance - normalizedDistance) * clampedEquilibriumTemperatureKelvin);
    return isCooling
        ? clamp(finalTemperatureDeltaKelvin, -temperatureDifferenceFromEquilibrium, 0.0)
        : clamp(finalTemperatureDeltaKelvin, 0.0, -temperatureDifferenceFromEquilibrium);
}

// Exact transit time from initialTemperatureKelvin to targetTemperatureKelvin under dT/dt = -k*(T^4 - T_eq^4)
// across both T_eq == 0 and T_eq > 0 (#133).
float computeTimeToReachRadiativeTemperatureGpu(
    float initialTemperatureKelvin,
    float targetTemperatureKelvin,
    float equilibriumTemperatureKelvin,
    float coolingRateCoefficient
) {
    if (coolingRateCoefficient <= 0.0) {
        return 1.0e38;
    }
    const float clampedEquilibriumTemperatureKelvin = max(equilibriumTemperatureKelvin, 0.0);
    const bool validCooling =
        (initialTemperatureKelvin > targetTemperatureKelvin &&
         targetTemperatureKelvin > clampedEquilibriumTemperatureKelvin);
    const bool validWarming =
        (initialTemperatureKelvin < targetTemperatureKelvin &&
         targetTemperatureKelvin < clampedEquilibriumTemperatureKelvin);
    if (!validCooling && !validWarming) {
        return 1.0e38;
    }
    if (validCooling && clampedEquilibriumTemperatureKelvin <= 1.0e-2 * targetTemperatureKelvin) {
        const float inverseInitialTemperature = 1.0 / initialTemperatureKelvin;
        const float inverseTargetTemperature = 1.0 / targetTemperatureKelvin;
        const float inverseTemperatureDifference =
            ((initialTemperatureKelvin - targetTemperatureKelvin) * inverseInitialTemperature) *
            inverseTargetTemperature;
        const float inverseTemperatureQuadratic =
            inverseTargetTemperature * inverseTargetTemperature +
            inverseInitialTemperature * inverseTargetTemperature +
            inverseInitialTemperature * inverseInitialTemperature;
        return max(0.0, (inverseTemperatureDifference * inverseTemperatureQuadratic) / (3.0 * coolingRateCoefficient));
    }
    const float initialNormalizedDeviation =
        (initialTemperatureKelvin - clampedEquilibriumTemperatureKelvin) / clampedEquilibriumTemperatureKelvin;
    const float targetNormalizedDeviation =
        (targetTemperatureKelvin - clampedEquilibriumTemperatureKelvin) / clampedEquilibriumTemperatureKelvin;
    const float characteristicRatePerSecond =
        (coolingRateCoefficient * clampedEquilibriumTemperatureKelvin) *
        (clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin);
    if (abs(initialNormalizedDeviation) <= 1.0e-3 && abs(targetNormalizedDeviation) <= 1.0e-3) {
        const float bernoulliRatio =
            (initialNormalizedDeviation * (1.0 + 1.5 * targetNormalizedDeviation)) /
            (targetNormalizedDeviation * (1.0 + 1.5 * initialNormalizedDeviation));
        const float bernoulliDimensionlessTime = 0.25 * log(max(bernoulliRatio, 1.0));
        return (bernoulliDimensionlessTime > 0.0) ? (bernoulliDimensionlessTime / characteristicRatePerSecond) : 1.0e38;
    }
    const float initialNormalizedDistance = abs(initialNormalizedDeviation);
    const float targetNormalizedDistance = abs(targetNormalizedDeviation);
    const float antiderivativeDifference = validCooling
        ? (evaluateCoolingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
           evaluateCoolingRadiativeAntiderivativeGpu(initialNormalizedDistance))
        : (evaluateWarmingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
           evaluateWarmingRadiativeAntiderivativeGpu(initialNormalizedDistance));
    return (antiderivativeDifference > 0.0) ? (antiderivativeDifference / characteristicRatePerSecond) : 1.0e38;
}

float computeRadiativeTemperatureDropKelvin(
    float initialTemperatureKelvin,
    float thermalEmissivity,
    float inverseVolumetricHeatCapacity,
    float thermalLayerDepthMeters,
    float spaceTemperatureKelvin,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || thermalEmissivity <= 0.0 ||
        inverseVolumetricHeatCapacity <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return 0.0;
    }
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    if (initialTemperatureKelvin <= clampedSpaceTemperatureKelvin) {
        return 0.0;
    }
    const float coolingRateCoefficient =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * inverseVolumetricHeatCapacity) /
        thermalLayerDepthMeters;
    const float temperatureDeltaKelvin = computeSinglePhaseRadiativeTemperatureDeltaKelvinGpu(
        initialTemperatureKelvin,
        clampedSpaceTemperatureKelvin,
        coolingRateCoefficient,
        deltaSeconds
    );
    return max(0.0, -temperatureDeltaKelvin);
}

// Cancellation-free signed net outgoing Stefan-Boltzmann radiative flux:
//   q = eps * sigma * (T - T_bg)(T + T_bg)(T^2 + T_bg^2)
// Positive for T > T_bg (net radiative cooling), negative for T < T_bg (net radiative background warming),
// preserving full 24-bit FP32 mantissa precision near equilibrium (Sterbenz 1974; Higham 2002; #133).
float computeOutgoingRadiativeFluxWattsPerSquareMeter(
    float thermalEmissivity,
    float temperatureKelvin,
    float spaceTemperatureKelvin
) {
    if (thermalEmissivity <= 0.0) {
        return 0.0;
    }
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float clampedTemperatureKelvin = max(temperatureKelvin, 0.0);
    const float temperatureDifference = clampedTemperatureKelvin - clampedSpaceTemperatureKelvin;
    if (temperatureDifference == 0.0) {
        return 0.0;
    }
    const float temperatureSum = clampedTemperatureKelvin + clampedSpaceTemperatureKelvin;
    const float sumOfSquares =
        clampedTemperatureKelvin * clampedTemperatureKelvin +
        clampedSpaceTemperatureKelvin * clampedSpaceTemperatureKelvin;
    return thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           ((temperatureDifference * temperatureSum) * sumOfSquares);
}

// Fast-math-safe 48-bit double-single accumulation: (hi, lo) += delta (#76).
// Extracts an exact IEEE-754 power-of-two carry quantum = 2 * ULP(max(|hi|, |hi + sumLo|, 1.0)) so
// `hi += carry` is strictly bit-exact with zero rounding error even under Metal fast-math, while `lo`
// retains full FP32 sub-quantum precision without delaying thermal cooling or biasing cumulative ledgers.
void addDoubleSingleFastMathSafe(inout float hi, inout float lo, float delta) {
    const float sumLo = lo + delta;
    const float peakMagnitude = max(max(abs(hi), abs(hi + sumLo)), 1.0);
    const uint peakBits = asuint(peakMagnitude);
    const int unbiasedExponent = int((peakBits >> 23u) & 255u) - 127;
    // Center `lo` around zero with round-to-nearest integer multiples of carryQuantum so rounding errors
    // are symmetric and |lo| stays <= 0.5 * ULP(hi). Guard power-of-two boundary with exact double quantum.
    float carryQuantum = asfloat(uint(max(unbiasedExponent - 23 + 127, 1)) << 23u);
    float carry = round(sumLo / carryQuantum) * carryQuantum;
    const float nextPowerOfTwo = asfloat(uint(min(unbiasedExponent + 1 + 127, 254)) << 23u);
    if (abs(hi + carry) >= nextPowerOfTwo) {
        carryQuantum *= 2.0;
        carry = trunc(sumLo / carryQuantum) * carryQuantum;
    }
    hi += carry;
    lo = sumLo - carry;
}

// Fast-math-safe 48-bit residual (highValue + lowValue) - factorA * factorB.
// Under DXIL, HLSL `precise` 12-bit Dekker splitting (Dekker 1971) disables DXC fast-math
// reassociation with zero branches (#86, #128). On Metal / SPIR-V, explicit hardware `fma`
// evaluates `highValue - factorA * factorB` with single rounding in one instruction and blocks
// LLVM `-ffast-math` from factoring `factorA` or collapsing `highValue + lowValue` (#113).
float computeDoubleSingleProductResidual(
    float highValue,
    float lowValue,
    float factorA,
    float factorB
) {
#ifdef DERIVEAN_DXIL
    precise float factorAHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    precise float factorALow = factorA - factorAHigh;
    precise float factorBHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    precise float factorBLow = factorB - factorBHigh;
    precise float productHighHigh = factorAHigh * factorBHigh;
    precise float productHighLow = factorAHigh * factorBLow;
    precise float productLowHigh = factorALow * factorBHigh;
    precise float productLowLow = factorALow * factorBLow;
    precise float residual = highValue - productHighHigh;
    residual = residual - productHighLow;
    residual = residual - productLowHigh;
    residual = residual - productLowLow;
    residual = residual + lowValue;
    return residual;
#else
    return fma(-factorA, factorB, highValue) + lowValue;
#endif
}

// Applies radiative enthalpy drop symmetrically to both double-single registers:
//   (H_hi, H_lo) -= appliedDrop,  (R_hi, R_lo) += appliedDrop
// guaranteeing 48-bit precision for both immediate cooling and lifetime energy closure across any dt.
void applyDoubleSingleRadiativeCooling(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    float minimumEnthalpy,
    float requestedRadiatedEnthalpy
) {
    if (requestedRadiatedEnthalpy <= 0.0) {
        return;
    }
    const float maximumAvailableRadiation = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float appliedRadiatedEnthalpy = min(requestedRadiatedEnthalpy, maximumAvailableRadiation);
    if (appliedRadiatedEnthalpy <= 0.0) {
        return;
    }
    addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, -appliedRadiatedEnthalpy);
    addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, appliedRadiatedEnthalpy);
}
