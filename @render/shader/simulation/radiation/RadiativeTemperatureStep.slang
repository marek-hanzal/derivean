#pragma once

#include "simulation/radiation/RadiativeAntiderivatives.slang"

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
    } else if (initialNormalizedDistance >= 0.3 && targetAntiderivative < 0.5) {
        // A cold column initially warms at nearly unit dimensionless rate.
        normalizedDistance = max(lowerDistanceBound, initialNormalizedDistance - dimensionlessTime);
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
        float candidateDistance;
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
        // The residual can exceed its tolerance even when the Newton correction rounds back to the same float.
        if (candidateDistance == normalizedDistance) {
            break;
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
