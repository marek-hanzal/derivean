#pragma once
// Cohesive Slice 4.1 + 4.2b + 4.3 deep interior mantle reservoir, 4-isotope radiogenic heating, 2-layer emergent Rayleigh-Benard
// convection & Turing lateral inhibition, heat-pipe, continuous Stefan growth/erosion, piecewise enthalpy-regime geothermal exchange (#141),
// 3-layer separation, Shaw (1970) & Katz et al. (2003) melt-capped batch melting, felsic conservation & Airy isostasy (1612 lines).
// References: Rayleigh (1916); Malkus & Veronis (1958); Chandrasekhar (1961); Turing (1952); Solomatov (1995, 2000); Turcotte & Schubert (2014); Korenaga (2008); Dye (2012); Sleep (1990); Schubert et al. (2001); Moore & Webb (2013); Corless & Jeffrey (2002); Voller, Cross & Markatos (1987); Airy (1855); McKenzie & Bickle (1988); Katz et al. (2003); Shaw (1970); Taylor & McLennan (1985); Hawkesworth & Kemp (2006).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "simulation/CrustAge.slang"

float computeOneMinusExpMinusXGpu(float x) {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x < 0.0625) {
        return x * (1.0 - x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0)))));
    }
    return 1.0 - exp(-x);
}

// Evaluates -ln(1 - fraction) without catastrophic cancellation for small fraction in [0, 1).
float computeNegativeLogarithmOneMinusFractionGpu(float fraction) {
    if (fraction <= 0.0) {
        return 0.0;
    }
    if (fraction < 0.0625) {
        return fraction *
            (1.0 + fraction *
                (0.5 + fraction *
                    ((1.0 / 3.0) + fraction *
                        (0.25 + fraction * (0.2 + fraction * (1.0 / 6.0))))));
    }
    return -log(max(1.0 - fraction, 1.0e-30));
}

// Solves w + ln(w) = r (Wright omega function, w > 0) for semigroup-exact Stefan basal thermal erosion.
float solveWrightOmegaGpu(float r) {
    if (r < -20.0) {
        return 0.0;
    }
    float w = (r < -1.0) ? exp(r) : max(r - log(max(r, 1.0)), 0.1);
    [unroll]
    for (int iteration = 0; iteration < 6; ++iteration) {
        const float safeW = max(w, 1.0e-20);
        const float f = safeW + log(safeW) - r;
        const float fp = 1.0 + 1.0 / safeW;
        w = max(safeW - f / fp, 1.0e-20);
    }
    return w;
}

float computeEffectiveBoundaryLayerThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float mantleTemperatureKelvin
) {
    const float baseThickness = max(crustParameters.y, 1.0);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float thinningSensitivity = plumeParameters.z;
    if (!enablePlumes || thinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const float referenceTemperatureKelvin = twoLayerParameters.y;
    const float anomalyKelvin = mantleTemperatureKelvin - referenceTemperatureKelvin;
    const float exponent = clamp(-thinningSensitivity * (anomalyKelvin / 500.0), -3.5, 2.0);
    return clamp(baseThickness * exp(exponent), 1.0, baseThickness * 8.0);
}

float computePlumeHeatPipeConductanceGpu(
    float4 convectionParameters,
    float4 plumeParameters,
    float mantleTemperatureKelvin,
    float crustThicknessMeters
) {
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float referenceConductance = plumeParameters.y;
    if (!enablePlumes || referenceConductance <= 0.0) {
        return 0.0;
    }
    const float excessAboveThreshold = mantleTemperatureKelvin - plumeParameters.x;
    if (excessAboveThreshold <= 0.0) {
        return 0.0;
    }
    const float normalizedThickness = max(0.0, crustThicknessMeters) / 500.0;
    const float lithosphereTransmission = 1.0 / (1.0 + normalizedThickness * normalizedThickness);
    const float normalizedExcess = excessAboveThreshold / 150.0;
    return referenceConductance * normalizedExcess * normalizedExcess * lithosphereTransmission;
}

// Conservative two-point finite-volume diffusive flux J_e = (L_e / d_e) * kappa * (T_first - T_second)
// on orthogonal SCVT Voronoi-Delaunay dual edges (Droniou 2014; Ringler et al. 2010).
// Never caps physical diffusivity; stiff geological steps use the GPU Chebyshev matrix-exponential solver
// (Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000) while non-stiff steps evaluate this exact flux inline.
float computePassiveMantleEdgeDiffusiveFluxGpu(
    float diffusivitySquareMetersPerSecond,
    float firstScalarKelvin,
    float secondScalarKelvin,
    float edgeLengthMeters,
    float centerDistanceMeters
) {
    if (diffusivitySquareMetersPerSecond <= 0.0 ||
        edgeLengthMeters <= 0.0 || centerDistanceMeters <= 0.0) {
        return 0.0;
    }
    const float geometricFactor = edgeLengthMeters / max(centerDistanceMeters, 1.0);
    return geometricFactor * diffusivitySquareMetersPerSecond * (firstScalarKelvin - secondScalarKelvin);
}

void advanceBroadInhibitionRelaxationGpu(
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow,
    float deltaSeconds,
    inout float broadUpperMantleDeltaHigh,
    inout float broadUpperMantleDeltaLow
) {
    const float broadDiffusivity = twoLayerParameters.w;
    const float broadLengthMeters = rayleighBenardParameters.x;
    if (deltaSeconds <= 0.0 || broadDiffusivity <= 0.0 || broadLengthMeters <= 0.0) {
        return;
    }
    const float safeLength = max(broadLengthMeters, 1.0);
    const float inverseTau = broadDiffusivity / (safeLength * safeLength);
    const float relaxationFactor = computeOneMinusExpMinusXGpu(inverseTau * deltaSeconds);
    const float deltaDifference =
        (upperMantleDeltaHigh - broadUpperMantleDeltaHigh) +
        (upperMantleDeltaLow - broadUpperMantleDeltaLow);
    const float broadIncrement = relaxationFactor * deltaDifference;
    if (broadIncrement != 0.0) {
        addDoubleSingleFastMathSafe(broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, broadIncrement);
    }
}

void advanceTwoLayerRayleighBenardVerticalExchangeGpu(
    float4 reservoirParameters,
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float4 rayleighPhysicsParameters,
    float broadUpperMantleDeltaHigh,
    float broadUpperMantleDeltaLow,
    float deltaSeconds,
    inout float upperMantleDeltaHigh,
    inout float upperMantleDeltaLow,
    inout float lowerMantleDeltaHigh,
    inout float lowerMantleDeltaLow,
    out float replenishedUpperMantleFractionOut
) {
    replenishedUpperMantleFractionOut = 0.0;
    const float totalHeatCapacity = reservoirParameters.z;
    const float upperFraction = clamp(twoLayerParameters.x, 0.01, 0.99);
    const float lowerFraction = 1.0 - upperFraction;
    const float rayleighPrefactor = rayleighBenardParameters.y;
    const float plumeConductanceRef = rayleighBenardParameters.z;
    const float plumeConductanceMax = max(rayleighBenardParameters.w, 0.0);
    if (deltaSeconds <= 0.0 || totalHeatCapacity <= 0.0 || rayleighPrefactor <= 0.0 || plumeConductanceRef <= 0.0) {
        return;
    }
    const float upperDelta = upperMantleDeltaHigh + upperMantleDeltaLow;
    const float lowerDelta = lowerMantleDeltaHigh + lowerMantleDeltaLow;
    const float broadDelta = broadUpperMantleDeltaHigh + broadUpperMantleDeltaLow;
    const float verticalDeltaT = (lowerMantleDeltaHigh - upperMantleDeltaHigh) + (lowerMantleDeltaLow - upperMantleDeltaLow);
    const float upperReferenceDelta = twoLayerParameters.y - reservoirParameters.x;
    const float regionalPlumeHeating = max(broadDelta - upperReferenceDelta, 0.0);
    const float inhibitionExcess = max(rayleighPhysicsParameters.w - 1.0, 0.0);
    const float buoyancyAnomaly =
        ((upperMantleDeltaHigh - broadUpperMantleDeltaHigh) + (upperMantleDeltaLow - broadUpperMantleDeltaLow)) -
        inhibitionExcess * regionalPlumeHeating;
    if (verticalDeltaT <= 0.0 || buoyancyAnomaly <= 0.0) {
        return;
    }
    // Physical local Rayleigh number with Frank-Kamenetskii viscosity (Rayleigh 1916; Chandrasekhar 1961; Solomatov 2000).
    const float upperTemp = reservoirParameters.x + upperDelta;
    const float viscScale = max(rayleighPhysicsParameters.y, 1.0);
    const float viscosityFactor = exp(clamp((twoLayerParameters.y - upperTemp) / viscScale, -6.0, 6.0));
    const float localRayleigh = (rayleighPrefactor * verticalDeltaT) / viscosityFactor;
    const float criticalRayleigh = max(rayleighPhysicsParameters.x, 1.0);
    if (localRayleigh <= criticalRayleigh) {
        return;
    }
    // Malkus-Veronis linear onset crossing over to Nu ~ Ra^(1/3) at high supercriticality.
    const float supercriticalEpsilon = (localRayleigh - criticalRayleigh) / criticalRayleigh;
    const float rayleighSupercriticality =
        supercriticalEpsilon / (1.0 + pow(supercriticalEpsilon, 2.0 / 3.0));
    const float anomalyScale = max(rayleighPhysicsParameters.z, 1.0);
    const float normalizedAnomaly = buoyancyAnomaly / anomalyScale;
    const float conduitConductance = min(
        rayleighSupercriticality * plumeConductanceRef * normalizedAnomaly,
        plumeConductanceMax
    );
    if (conduitConductance <= 0.0) {
        return;
    }
    const float reducedHeatCapacity = upperFraction * lowerFraction * totalHeatCapacity;
    const float relaxationFactor =
        computeOneMinusExpMinusXGpu((conduitConductance * deltaSeconds) / max(reducedHeatCapacity, 1.0));
    // Physical lower-to-upper asthenosphere mass-replacement fraction driving fresh mantle melt replenishment:
    //   M_upper * c_p * dT_upper = dM_upwell * c_p * (T_lower - T_upper)
    //   => dM_upwell / M_upper = upperIncrement / verticalDeltaT = lowerFraction * relaxationFactor.
    replenishedUpperMantleFractionOut = lowerFraction * relaxationFactor;
    const float exchangeDelta = verticalDeltaT * relaxationFactor;
    const float upperIncrement = lowerFraction * exchangeDelta;
    const float lowerDecrement = upperFraction * exchangeDelta;
    if (upperIncrement != 0.0) {
        addDoubleSingleFastMathSafe(upperMantleDeltaHigh, upperMantleDeltaLow, upperIncrement);
    }
    if (lowerDecrement != 0.0) {
        addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, -lowerDecrement);
    }
}

float computeRawActiveEquilibriumTotalThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float currentCrustThicknessMeters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin,
    out float boundaryLayerThicknessOut
) {
    const float crustConductivity = crustParameters.x;
    boundaryLayerThicknessOut = computeEffectiveBoundaryLayerThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters, mantleTemperatureKelvin
    );
    const float maximumLithosphereThickness = crustParameters.w;
    const float convectiveReferenceTemperature = convectionParameters.x;
    const float convectiveReferenceFlux = convectionParameters.y;
    const float convectiveExponent = convectionParameters.z;

    const float temperatureContrast = max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const float referenceContrast = max(convectiveReferenceTemperature - 300.0, 1.0);
    const float normalizedContrast = temperatureContrast / referenceContrast;
    const float heatPipeFlux =
        computePlumeHeatPipeConductanceGpu(
            convectionParameters, plumeParameters, mantleTemperatureKelvin, currentCrustThicknessMeters
        ) *
        temperatureContrast;
    const float convectiveFlux =
        max(convectiveReferenceFlux * pow(normalizedContrast, convectiveExponent) + heatPipeFlux, 1.0e-5);
    return clamp(
        (crustConductivity * temperatureContrast) / convectiveFlux,
        1.0e-3,
        maximumLithosphereThickness + boundaryLayerThicknessOut
    );
}

float advanceCrustThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float crustSolidusTemperatureKelvin,
    float currentCrustThicknessMeters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin,
    float surfaceSolidFraction,
    float deltaSeconds
) {
    const float crustDiffusivity = crustParameters.z;
    const float maximumLithosphereThickness = crustParameters.w;
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enableCrustGrowth = ((interiorFlags & 2u) != 0u);
    const float clampedCrust = clamp(currentCrustThicknessMeters, 0.0, maximumLithosphereThickness);
    if (!enableCrustGrowth || deltaSeconds <= 0.0 || crustDiffusivity <= 0.0) {
        return clampedCrust;
    }

    const float twoKappaDt = 2.0 * crustDiffusivity * deltaSeconds;
    const float currentSquared = clampedCrust * clampedCrust;
    const bool isMoltenSilicateSurface =
        (surfaceSolidFraction < kRheologicalLockupSolidFraction) &&
        (surfaceTemperatureKelvin >= crustSolidusTemperatureKelvin);
    if (isMoltenSilicateSurface) {
        return sqrt(max(0.0, currentSquared - twoKappaDt));
    }
    if (mantleTemperatureKelvin - surfaceTemperatureKelvin <= 1.0e-3) {
        return clampedCrust;
    }

    float boundaryLayerThickness = 1.0;
    const float rawEquilibriumTotalThickness = computeRawActiveEquilibriumTotalThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters,
        clampedCrust, mantleTemperatureKelvin, surfaceTemperatureKelvin, boundaryLayerThickness
    );
    const float equilibriumThickness = clamp(
        rawEquilibriumTotalThickness - boundaryLayerThickness,
        0.0,
        maximumLithosphereThickness
    );
    if (clampedCrust < equilibriumThickness) {
        const float equilibriumSquared = equilibriumThickness * equilibriumThickness;
        const float relaxationFactor = computeOneMinusExpMinusXGpu(twoKappaDt / equilibriumSquared);
        const float updatedSquared = max(0.0, currentSquared + (equilibriumSquared - currentSquared) * relaxationFactor);
        return clamp(sqrt(updatedSquared), clampedCrust, equilibriumThickness);
    }
    if (clampedCrust > equilibriumThickness) {
        const float currentTotalThickness = clampedCrust + boundaryLayerThickness;
        const float initialExcessRatio =
            (currentTotalThickness - rawEquilibriumTotalThickness) / rawEquilibriumTotalThickness;
        if (initialExcessRatio <= 1.0e-7) {
            return equilibriumThickness;
        }
        const float decayArgument =
            (crustDiffusivity * deltaSeconds) / (rawEquilibriumTotalThickness * rawEquilibriumTotalThickness);
        const float rhs = initialExcessRatio + log(initialExcessRatio) - decayArgument;
        const float updatedExcessRatio = solveWrightOmegaGpu(rhs);
        const float updatedTotalThickness = rawEquilibriumTotalThickness * (1.0 + updatedExcessRatio);
        return clamp(updatedTotalThickness - boundaryLayerThickness, equilibriumThickness, clampedCrust);
    }
    return clampedCrust;
}

// Fast-math-safe 12-bit mantissa truncation so 12-bit x 12-bit products fit exactly in IEEE-754 FP32 (24 bits).
float truncateFloatMantissa12Gpu(float value) {
    return asfloat(asuint(value) & 0xFFFFF000u);
}

// Subtracts exact surface energy (surfaceDepthDeltaTheta * rho_s * c_p,s) / C_u from 48-bit (mantleDeltaHigh, Low)
// using fast-math-safe 12x12-bit exact products so multi-kyr 2-layer GPU closure stays < 1e-11.
void subtractFastMathSafeSurfaceEnergyFromMantleGpu(
    float surfaceDepthDeltaTheta,
    float volumetricHeatCapacity,
    float4 inverseUpperHeatCapacitySplit,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow
) {
    const float sHi = truncateFloatMantissa12Gpu(surfaceDepthDeltaTheta);
    const float sLo = surfaceDepthDeltaTheta - sHi;
    const float vHi = truncateFloatMantissa12Gpu(volumetricHeatCapacity);
    const float vLo = volumetricHeatCapacity - vHi;

    const float e0 = sHi * vHi;
    const float eRem = (sHi * vLo + sLo * vHi) + (sLo * vLo);
    const float e0Hi = truncateFloatMantissa12Gpu(e0);
    const float e0Lo = e0 - e0Hi;
    const float eRemHi = truncateFloatMantissa12Gpu(eRem);
    const float eRemLo = eRem - eRemHi;

    const float invHi = inverseUpperHeatCapacitySplit.x;
    const float invMid = inverseUpperHeatCapacitySplit.y;
    const float invLow = inverseUpperHeatCapacitySplit.z;

    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0 * invLow);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemHi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemLo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRem * invMid);
}

// Integrates the surface flux for a constant source in one enthalpy regime. With reduced
// capacity C and conductance G, the contrast obeys D' = source - (G / C) * D.
float computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
    float reducedHeatCapacity,
    float contrastKelvin,
    float signedSourceKelvinPerSecond,
    float durationSeconds,
    float relaxationArgument,
    float relaxedFraction
) {
    // 1 - (1 - exp(-x)) / x, evaluated without cancellation for small x.
    const float sourceTransferFraction = relaxationArgument < 0.125
        ? relaxationArgument * (0.5 - relaxationArgument *
            ((1.0 / 6.0) - relaxationArgument * ((1.0 / 24.0) - relaxationArgument * (1.0 / 120.0))))
        : 1.0 - relaxedFraction / relaxationArgument;
    return reducedHeatCapacity *
        (contrastKelvin * relaxedFraction + signedSourceKelvinPerSecond * durationSeconds * sourceTransferFraction);
}

// Advance to the first of a phase boundary, a cooling-to-heating reversal, or the end of the interval.
void advanceGeothermalExchangeRegimeGpu(
    float conductanceWattsPerSquareMeterKelvin,
    float reducedHeatCapacityJoulesPerSquareMeterKelvin,
    bool hasPhaseBoundary,
    float boundaryEnergyMagnitudeJoulesPerSquareMeter,
    float signedSourceKelvinPerSecond,
    inout float remainingSeconds,
    inout float remainingTemperatureContrastMagnitudeKelvin,
    inout float accumulatedEnergyMagnitudeJoulesPerSquareMeter
) {
    if (reducedHeatCapacityJoulesPerSquareMeterKelvin <= 0.0 ||
        (hasPhaseBoundary && boundaryEnergyMagnitudeJoulesPerSquareMeter <= 0.0)) {
        return;
    }

    const float relaxationRate = conductanceWattsPerSquareMeterKelvin / reducedHeatCapacityJoulesPerSquareMeterKelvin;
    const float initialContrastKelvin = remainingTemperatureContrastMagnitudeKelvin;
    float stageSeconds = remainingSeconds;
    bool reversesDirection = false;
    if (signedSourceKelvinPerSecond < 0.0) {
        const float reversalRatio = initialContrastKelvin * relaxationRate / -signedSourceKelvinPerSecond;
        const float reversalArgument = reversalRatio < 0.0625
            ? computeNegativeLogarithmOneMinusFractionGpu(reversalRatio / (1.0 + reversalRatio))
            : log(1.0 + reversalRatio);
        const float reversalSeconds = reversalArgument / relaxationRate;
        reversesDirection = reversalSeconds < stageSeconds;
        stageSeconds = min(stageSeconds, reversalSeconds);
    }
    const float relaxationArgument = relaxationRate * stageSeconds;
    const float relaxedFraction = computeOneMinusExpMinusXGpu(relaxationArgument);
    const float initialAsymptoticEnergy = reducedHeatCapacityJoulesPerSquareMeterKelvin * initialContrastKelvin;
    const float stageEnergy = signedSourceKelvinPerSecond == 0.0
        ? initialAsymptoticEnergy * relaxedFraction
        : computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
            reducedHeatCapacityJoulesPerSquareMeterKelvin, initialContrastKelvin,
            signedSourceKelvinPerSecond, stageSeconds, relaxationArgument, relaxedFraction
        );

    if (hasPhaseBoundary && stageEnergy > boundaryEnergyMagnitudeJoulesPerSquareMeter) {
        float crossingSeconds;
        float crossingContrastKelvin;
        if (signedSourceKelvinPerSecond == 0.0) {
            const float boundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / initialAsymptoticEnergy;
            crossingSeconds =
                (reducedHeatCapacityJoulesPerSquareMeterKelvin / conductanceWattsPerSquareMeterKelvin) *
                computeNegativeLogarithmOneMinusFractionGpu(boundaryFraction);
            crossingContrastKelvin = initialContrastKelvin * (1.0 - boundaryFraction);
        } else {
            // Flux has one sign before a reversal. Bracket the phase crossing inside that monotone segment.
            const float boundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / stageEnergy;
            float upperSeconds = stageSeconds * (signedSourceKelvinPerSecond > 0.0
                ? sqrt(boundaryFraction) : boundaryFraction);
            if (signedSourceKelvinPerSecond > 0.0 && boundaryEnergyMagnitudeJoulesPerSquareMeter < initialAsymptoticEnergy) {
                const float sourceFreeBoundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / initialAsymptoticEnergy;
                upperSeconds = min(upperSeconds,
                    computeNegativeLogarithmOneMinusFractionGpu(sourceFreeBoundaryFraction) / relaxationRate);
            }
            float lowerSeconds = 0.0;
            [loop]
            for (int iteration = 0; iteration < 22; ++iteration) {
                const float midpointSeconds = 0.5 * (lowerSeconds + upperSeconds);
                const float midpointArgument = relaxationRate * midpointSeconds;
                const float midpointEnergy = computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
                    reducedHeatCapacityJoulesPerSquareMeterKelvin, initialContrastKelvin, signedSourceKelvinPerSecond,
                    midpointSeconds, midpointArgument, computeOneMinusExpMinusXGpu(midpointArgument)
                );
                if (midpointEnergy < boundaryEnergyMagnitudeJoulesPerSquareMeter) {
                    lowerSeconds = midpointSeconds;
                } else {
                    upperSeconds = midpointSeconds;
                }
            }
            crossingSeconds = 0.5 * (lowerSeconds + upperSeconds);
            crossingContrastKelvin = initialContrastKelvin + signedSourceKelvinPerSecond * crossingSeconds -
                boundaryEnergyMagnitudeJoulesPerSquareMeter / reducedHeatCapacityJoulesPerSquareMeterKelvin;
        }
        remainingSeconds = max(0.0, remainingSeconds - crossingSeconds);
        remainingTemperatureContrastMagnitudeKelvin = max(0.0, crossingContrastKelvin);
        accumulatedEnergyMagnitudeJoulesPerSquareMeter += boundaryEnergyMagnitudeJoulesPerSquareMeter;
        return;
    }

    accumulatedEnergyMagnitudeJoulesPerSquareMeter += max(0.0, stageEnergy);
    remainingTemperatureContrastMagnitudeKelvin = 0.0;
    remainingSeconds = reversesDirection ? max(0.0, remainingSeconds - stageSeconds) : 0.0;
}

float computeReducedTwoReservoirHeatCapacityGpu(
    float surfaceArealHeatCapacityJoulesPerSquareMeterKelvin,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin
) {
    if (surfaceArealHeatCapacityJoulesPerSquareMeterKelvin <= 0.0 ||
        mantleArealHeatCapacityJoulesPerSquareMeterKelvin <= 0.0) {
        return 0.0;
    }
    return surfaceArealHeatCapacityJoulesPerSquareMeterKelvin /
        (1.0 + surfaceArealHeatCapacityJoulesPerSquareMeterKelvin / mantleArealHeatCapacityJoulesPerSquareMeterKelvin);
}

// Traverse up to three consecutive enthalpy regimes in one direction (Voller, Cross & Markatos 1987).
// A radiogenic source can stop a cooling leg at thermal balance before the heating leg begins.
float advanceDirectionalGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
    float initialTemperatureContrastMagnitudeKelvin,
    bool isHeatingDirection,
    float signedSourceKelvinPerSecond,
    float conductanceWattsPerSquareMeterKelvin,
    inout float remainingSeconds
) {
    const float surfaceReferenceArealHeatCapacity = surfaceDepthMeters / inverseVolumetricHeatCapacity;
    const float liquidReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
        surfaceReferenceArealHeatCapacity,
        mantleArealHeatCapacityJoulesPerSquareMeterKelvin
    );

    const float latentTemperatureEquivalentKelvin =
        computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    const bool hasPhaseTransition = (latentTemperatureEquivalentKelvin > 0.0);

    float firstStageReducedHeatCapacity = liquidReducedHeatCapacity;
    float secondStageReducedHeatCapacity = liquidReducedHeatCapacity;
    float thirdStageReducedHeatCapacity = liquidReducedHeatCapacity;
    bool firstStageHasPhaseBoundary = false;
    bool firstStageActive = true;
    bool secondStageActive = false;
    float firstStageBoundaryEnergyJoulesPerSquareMeter = 0.0;
    float secondStageBoundaryEnergyJoulesPerSquareMeter = 0.0;

    if (hasPhaseTransition) {
        const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
        const float solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
        const float liquidusTemperatureKelvin =
            max(thermodynamicMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
        const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
        const bool isIsothermalPhaseTransition = (meltingIntervalKelvin <= 1.0e-4);

        const float solidusSpecificEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
        const float liquidusSpecificEnthalpy =
            computeLiquidusSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
        const float solidusDepthEnthalpy = surfaceDepthMeters * solidusSpecificEnthalpy;
        const float liquidusDepthEnthalpy = surfaceDepthMeters * liquidusSpecificEnthalpy;
        const float totalMushEnergyJoulesPerSquareMeter =
            max(0.0, liquidusDepthEnthalpy - solidusDepthEnthalpy) / inverseVolumetricHeatCapacity;

        const float solidReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
            surfaceReferenceArealHeatCapacity * solidHeatCapacityRatio,
            mantleArealHeatCapacityJoulesPerSquareMeterKelvin
        );

        // On an isothermal plateau (T_solidus == T_liquidus), surface temperature stays constant while latent heat
        // changes (C_surface -> infinity), so mantle relaxes exponentially with C_mantle alone.
        // On a finite-width melting interval (T_solidus < T_liquidus), effective surface heat capacity in the mush
        // is C_surface,ref * (enthalpy_liquidus - enthalpy_solidus) / (T_liquidus - T_solidus).
        float mushReducedHeatCapacity = mantleArealHeatCapacityJoulesPerSquareMeterKelvin;
        if (!isIsothermalPhaseTransition) {
            const float mushEffectiveHeatCapacityRatio =
                max(liquidusSpecificEnthalpy - solidusSpecificEnthalpy, 0.0) / meltingIntervalKelvin;
            mushReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
                surfaceReferenceArealHeatCapacity * mushEffectiveHeatCapacityRatio,
                mantleArealHeatCapacityJoulesPerSquareMeterKelvin
            );
        }

        const float depthEnthalpyBelowSolidus =
            (solidusDepthEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow;
        const float depthEnthalpyAboveLiquidus =
            (surfaceEnthalpyHigh - liquidusDepthEnthalpy) + surfaceEnthalpyLow;

        // Heating traverses Solid -> Mush/Isothermal -> Liquid; cooling traverses Liquid -> Mush/Isothermal -> Solid.
        const float firstBoundaryDepthEnthalpy =
            isHeatingDirection ? depthEnthalpyBelowSolidus : depthEnthalpyAboveLiquidus;
        const float secondBoundaryDepthEnthalpy =
            isHeatingDirection ? (-depthEnthalpyAboveLiquidus) : (-depthEnthalpyBelowSolidus);

        firstStageReducedHeatCapacity = isHeatingDirection ? solidReducedHeatCapacity : liquidReducedHeatCapacity;
        secondStageReducedHeatCapacity = mushReducedHeatCapacity;
        thirdStageReducedHeatCapacity = isHeatingDirection ? liquidReducedHeatCapacity : solidReducedHeatCapacity;
        firstStageHasPhaseBoundary = true;
        firstStageActive = (firstBoundaryDepthEnthalpy > 0.0);
        secondStageActive = (secondBoundaryDepthEnthalpy > 0.0);
        firstStageBoundaryEnergyJoulesPerSquareMeter =
            firstStageActive ? (firstBoundaryDepthEnthalpy / inverseVolumetricHeatCapacity) : 0.0;
        secondStageBoundaryEnergyJoulesPerSquareMeter = secondStageActive
            ? (firstStageActive
                   ? totalMushEnergyJoulesPerSquareMeter
                   : (secondBoundaryDepthEnthalpy / inverseVolumetricHeatCapacity))
            : 0.0;
    }

    float remainingContrastMagnitudeKelvin = initialTemperatureContrastMagnitudeKelvin;
    float accumulatedEnergyMagnitudeJoulesPerSquareMeter = 0.0;

    for (int regimeStageIndex = 0; regimeStageIndex < 3; ++regimeStageIndex) {
        if (remainingSeconds <= 0.0 ||
            (remainingContrastMagnitudeKelvin <= 0.0 && signedSourceKelvinPerSecond <= 0.0)) {
            break;
        }
        bool stageActive = true;
        bool stageHasPhaseBoundary = false;
        float stageReducedHeatCapacity = thirdStageReducedHeatCapacity;
        float stageBoundaryEnergyJoulesPerSquareMeter = 0.0;
        if (regimeStageIndex == 0) {
            stageActive = firstStageActive;
            stageHasPhaseBoundary = firstStageHasPhaseBoundary;
            stageReducedHeatCapacity = firstStageReducedHeatCapacity;
            stageBoundaryEnergyJoulesPerSquareMeter = firstStageBoundaryEnergyJoulesPerSquareMeter;
        } else if (regimeStageIndex == 1) {
            stageActive = secondStageActive;
            stageHasPhaseBoundary = true;
            stageReducedHeatCapacity = secondStageReducedHeatCapacity;
            stageBoundaryEnergyJoulesPerSquareMeter = secondStageBoundaryEnergyJoulesPerSquareMeter;
        }
        if (!stageActive) {
            continue;
        }
        advanceGeothermalExchangeRegimeGpu(
            conductanceWattsPerSquareMeterKelvin,
            stageReducedHeatCapacity,
            stageHasPhaseBoundary,
            stageBoundaryEnergyJoulesPerSquareMeter,
            signedSourceKelvinPerSecond,
            remainingSeconds,
            remainingContrastMagnitudeKelvin,
            accumulatedEnergyMagnitudeJoulesPerSquareMeter
        );
    }

    return isHeatingDirection
        ? accumulatedEnergyMagnitudeJoulesPerSquareMeter
        : -accumulatedEnergyMagnitudeJoulesPerSquareMeter;
}

// A positive mantle source can reverse a cooling trajectory at most once. Use the same
// piecewise solver before and after the reversal, starting at the actual turnaround enthalpy.
float computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
    float initialTemperatureContrastKelvin,
    float conductanceWattsPerSquareMeterKelvin,
    float deltaSeconds,
    float radiogenicDeltaKelvin
) {
    if (conductanceWattsPerSquareMeterKelvin <= 0.0 ||
        (initialTemperatureContrastKelvin == 0.0 && radiogenicDeltaKelvin <= 0.0)) {
        return 0.0;
    }
    const float sourceKelvinPerSecond = radiogenicDeltaKelvin / deltaSeconds;
    float remainingSeconds = deltaSeconds;
    float contrastMagnitudeKelvin = abs(initialTemperatureContrastKelvin);
    bool isHeatingDirection = initialTemperatureContrastKelvin >= 0.0;
    float totalExchange = 0.0;
    [loop]
    for (int directionIndex = 0; directionIndex < 2; ++directionIndex) {
        const float directionalExchange = advanceDirectionalGeothermalExchangeJoulesPerSquareMeterGpu(
            thermodynamicMaterial, surfaceDepthMeters, inverseVolumetricHeatCapacity,
            surfaceEnthalpyHigh, surfaceEnthalpyLow, mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
            contrastMagnitudeKelvin, isHeatingDirection,
            isHeatingDirection ? sourceKelvinPerSecond : -sourceKelvinPerSecond,
            conductanceWattsPerSquareMeterKelvin, remainingSeconds
        );
        totalExchange += directionalExchange;
        if (isHeatingDirection || remainingSeconds <= 0.0 || sourceKelvinPerSecond <= 0.0) {
            break;
        }
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, directionalExchange * inverseVolumetricHeatCapacity);
        contrastMagnitudeKelvin = 0.0;
        isHeatingDirection = true;
    }
    return totalExchange;
}

// Resolve an active mantle floor chronologically. Short substeps keep a floor that is reached and
// released within the same macro step from being hidden by a final-state donor limit.
float computeFloorLimitedGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    uint thermodynamicMaterialIndex,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float mantleArealHeatCapacity,
    float minimumMantleTemperatureKelvin,
    float initialHeadroomKelvin,
    float conductance,
    float deltaSeconds,
    float radiogenicDeltaKelvin
) {
    // Refine only when the minimum could limit the transfer. Each interval can spend only heat
    // produced by the end of that interval, reserving any dose needed to reach the mantle floor.
    const int substepCount = 128;
    const float substepSeconds = deltaSeconds / float(substepCount);
    const float substepRadiogenicDeltaKelvin = radiogenicDeltaKelvin / float(substepCount);
    float headroomKelvin = initialHeadroomKelvin;
    float totalExchangeHigh = 0.0;
    float totalExchangeLow = 0.0;

    [loop]
    for (int substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        const float specificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceDepthMeters;
        float surfaceTemperatureKelvin = specificEnthalpy;
        float solidFraction = 0.0;
        uint surfaceMaterialIndex = thermodynamicMaterialIndex;
        bool isLocked = false;
        equilibratePhaseFromEnthalpy(
            specificEnthalpy, thermodynamicMaterial, thermodynamicMaterialIndex,
            surfaceTemperatureKelvin, solidFraction, surfaceMaterialIndex, isLocked
        );
        const float contrastKelvin = (minimumMantleTemperatureKelvin - surfaceTemperatureKelvin) + max(0.0, headroomKelvin);
        const float usableSourceKelvin = max(0.0, substepRadiogenicDeltaKelvin - max(0.0, -headroomKelvin));
        const float exchangeSeconds = headroomKelvin < 0.0 && contrastKelvin >= 0.0
            ? substepSeconds * (usableSourceKelvin / substepRadiogenicDeltaKelvin)
            : substepSeconds;
        const float requestedExchange = exchangeSeconds > 0.0
            ? computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
                thermodynamicMaterial, surfaceDepthMeters, inverseVolumetricHeatCapacity,
                surfaceEnthalpyHigh, surfaceEnthalpyLow, mantleArealHeatCapacity,
                contrastKelvin, conductance, exchangeSeconds, usableSourceKelvin
            )
            : 0.0;
        headroomKelvin += substepRadiogenicDeltaKelvin;
        const float maximumMantleLoss = max(0.0, headroomKelvin) * mantleArealHeatCapacity;
        const float maximumSurfaceGain =
            max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow) / inverseVolumetricHeatCapacity;
        const float maximumSurfaceLoss =
            max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow) / inverseVolumetricHeatCapacity;
        const float exchange = clamp(requestedExchange, -maximumSurfaceLoss, min(maximumSurfaceGain, maximumMantleLoss));
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, exchange * inverseVolumetricHeatCapacity);
        addDoubleSingleFastMathSafe(totalExchangeHigh, totalExchangeLow, exchange);
        headroomKelvin -= exchange / mantleArealHeatCapacity;
    }
    return totalExchangeHigh + totalExchangeLow;
}

// The volumetric source heats the mantle and its ledger even with an insulated surface.
void applyRadiogenicMantleHeatingGpu(
    float radiogenicDeltaKelvin,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow,
    inout float cumulativeRadiogenicHigh,
    inout float cumulativeRadiogenicLow
) {
    if (radiogenicDeltaKelvin > 0.0) {
        addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, radiogenicDeltaKelvin);
        addDoubleSingleFastMathSafe(cumulativeRadiogenicHigh, cumulativeRadiogenicLow, radiogenicDeltaKelvin);
    }
}

// Applies radiogenic heating and exact energy-conserving 48-bit thermal exchange for one column:
//   reservoirParameters  = (initialMantleTempK, minMantleTempK, totalMantleArealHeatCap [J/(m^2*K)], radiogenicDeltaT [K])
//   crustParameters      = (crustConductivity, boundaryLayerMinThickness, crustDiffusivity, maxLithosphereThickness)
//   convectionParameters = (convRefTempK, convRefFlux, convNusseltExp, flags: bit0=geothermal, bit1=crust, bit2=plumes, bit3=twoLayer)
//   plumeParameters      = (heatPipeThresholdK, heatPipeRefConductance, boundaryLayerThinningSens, upperLateralDiffusivity)
//   twoLayerParameters   = (activeUpperHeatCapFraction, upperMantleRefTempK, lowerLateralDiffusivity, broadInhibitionDiffusivity)
//   inverseUpperHeatCapacitySplit = (invCuHigh12, invCuMid12, invCuLow24, initialMantleTemperatureLow)
void advanceInteriorThermalColumnGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float4 inverseUpperHeatCapacitySplit,
    float crustSolidusTemperatureKelvin,
    GpuMaterialParameters thermoMaterial,
    uint thermoMaterialIndex,
    float surfaceDepthMeters,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float deltaSeconds,
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow,
    inout float crustThicknessMeters,
    out float basalGeothermalFluxOut,
    inout float cumulativeRadiogenicHigh,
    inout float cumulativeRadiogenicLow,
    inout float cumulativeGeothermalHigh,
    inout float cumulativeGeothermalLow
) {
    basalGeothermalFluxOut = 0.0;
    const float activeUpperFraction = clamp(twoLayerParameters.x, 0.01, 1.0);
    const float mantleArealHeatCapacity = reservoirParameters.z * activeUpperFraction;
    if (deltaSeconds <= 0.0 || mantleArealHeatCapacity <= 0.0) {
        return;
    }

    const float radiogenicDeltaKelvin = max(0.0, reservoirParameters.w);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enableGeothermal = ((interiorFlags & 1u) != 0u);
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (!enableGeothermal || surfaceDepthMeters <= 0.0 || invVolHeatCap <= 0.0) {
        applyRadiogenicMantleHeatingGpu(
            radiogenicDeltaKelvin, mantleDeltaHigh, mantleDeltaLow, cumulativeRadiogenicHigh, cumulativeRadiogenicLow
        );
        return;
    }

    const float initialMantleTemperature = reservoirParameters.x;
    const float minimumMantleTemperature = reservoirParameters.y;
    // Use the source midpoint to estimate the coefficients held constant during this exchange.
    const float midpointMantleTemperatureKelvin = max(
        initialMantleTemperature + (mantleDeltaHigh + mantleDeltaLow + 0.5 * radiogenicDeltaKelvin),
        minimumMantleTemperature
    );

    // 2. Equilibrate current surface enthalpy to evaluate conductive/convective crust thickness and temperature contrast.
    const float preSpecificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceDepthMeters;
    float preSurfaceTemp = preSpecificEnthalpy;
    float preSolidFraction = 0.0;
    uint preMaterialSlot = thermoMaterialIndex;
    bool preLocked = false;
    equilibratePhaseFromEnthalpy(
        preSpecificEnthalpy,
        thermoMaterial,
        thermoMaterialIndex,
        preSurfaceTemp,
        preSolidFraction,
        preMaterialSlot,
        preLocked
    );

    const float previousCrustThickness = max(0.0, crustThicknessMeters);
    const float updatedCrustThickness = advanceCrustThicknessGpu(
        crustParameters,
        convectionParameters,
        plumeParameters,
        twoLayerParameters,
        crustSolidusTemperatureKelvin,
        previousCrustThickness,
        midpointMantleTemperatureKelvin,
        preSurfaceTemp,
        preSolidFraction,
        deltaSeconds
    );
    crustThicknessMeters = updatedCrustThickness;

    const float midpointCrustThickness = 0.5 * (previousCrustThickness + updatedCrustThickness);
    const float boundaryLayerThickness = computeEffectiveBoundaryLayerThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters, midpointMantleTemperatureKelvin
    );
    const float effectiveThickness = max(midpointCrustThickness + boundaryLayerThickness, 1.0);
    const float conductiveConductance = crustParameters.x / effectiveThickness;
    const float heatPipeConductance = computePlumeHeatPipeConductanceGpu(
        convectionParameters, plumeParameters, midpointMantleTemperatureKelvin, midpointCrustThickness
    );
    const float conductance = conductiveConductance + heatPipeConductance;

    // Distribute the analytically integrated isotope dose at its mean rate within this thermal step.
    // The piecewise exchange integrates that source as it is produced (Voller, Cross & Markatos 1987 for the enthalpy regimes).
    const float rawMantleDeltaKelvin =
        (mantleDeltaHigh + mantleDeltaLow) + inverseUpperHeatCapacitySplit.w;
    const bool isMantleAtMinimumFloor =
        (initialMantleTemperature + rawMantleDeltaKelvin <= minimumMantleTemperature);
    const float initialTemperatureContrastKelvin = isMantleAtMinimumFloor
        ? (minimumMantleTemperature - preSurfaceTemp)
        : ((initialMantleTemperature - preSurfaceTemp) + rawMantleDeltaKelvin);
    const float initialHeadroomKelvin = (initialMantleTemperature - minimumMantleTemperature) + rawMantleDeltaKelvin;
    // The contrast is bounded above by its initial value or the forced equilibrium. At that
    // equilibrium the mantle still warms, so only the initial flux can deplete the headroom.
    const float maximumHeadroomLossKelvin =
        max(0.0, conductance * initialTemperatureContrastKelvin * deltaSeconds / mantleArealHeatCapacity - radiogenicDeltaKelvin);
    // With both reservoirs at or above the floor, passive exchange and a positive source preserve that bound.
    const bool mayReachMantleFloor = radiogenicDeltaKelvin > 0.0 && conductance > 0.0 &&
        (initialHeadroomKelvin < 0.0 || preSurfaceTemp < minimumMantleTemperature) &&
        initialHeadroomKelvin < maximumHeadroomLossKelvin;
    const float requestedExchangeJPerM2 = mayReachMantleFloor
        ? computeFloorLimitedGeothermalExchangeJoulesPerSquareMeterGpu(
            thermoMaterial, thermoMaterialIndex, surfaceDepthMeters, invVolHeatCap,
            surfaceEnthalpyHigh, surfaceEnthalpyLow, minimumSurfaceEnthalpy, maximumSurfaceEnthalpy,
            mantleArealHeatCapacity, minimumMantleTemperature, initialHeadroomKelvin,
            conductance, deltaSeconds, radiogenicDeltaKelvin
        )
        : computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
            thermoMaterial, surfaceDepthMeters, invVolHeatCap, surfaceEnthalpyHigh, surfaceEnthalpyLow,
            mantleArealHeatCapacity, initialTemperatureContrastKelvin, conductance, deltaSeconds, radiogenicDeltaKelvin
        );

    applyRadiogenicMantleHeatingGpu(
        radiogenicDeltaKelvin, mantleDeltaHigh, mantleDeltaLow, cumulativeRadiogenicHigh, cumulativeRadiogenicLow
    );
    const float finalUncoupledMantleDeltaKelvin =
        (mantleDeltaHigh + mantleDeltaLow) + inverseUpperHeatCapacitySplit.w;
    const float maxSurfaceGainEnthalpy = max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
    const float maxSurfaceLossEnthalpy = max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow);
    const float maxSurfaceGainJPerM2 = maxSurfaceGainEnthalpy / invVolHeatCap;
    const float maxSurfaceLossJPerM2 = maxSurfaceLossEnthalpy / invVolHeatCap;
    const float mantleHeadroomAboveMinimumKelvin = max(
        0.0, (initialMantleTemperature - minimumMantleTemperature) + finalUncoupledMantleDeltaKelvin
    );
    const float maxMantleLossJPerM2 = mantleHeadroomAboveMinimumKelvin * mantleArealHeatCapacity;

    const float appliedExchangeJPerM2 = clamp(
        requestedExchangeJPerM2,
        -maxSurfaceLossJPerM2,
        min(maxSurfaceGainJPerM2, maxMantleLossJPerM2)
    );

    // 4. Symmetric 48-bit transfer: rho_s*c_p,s * delta(h*theta) + C_u * delta(T_u) == 0 to < 1e-11 even under fast-math.
    const float surfaceDepthDeltaTheta = appliedExchangeJPerM2 * invVolHeatCap;
    const float volumetricHeatCapacity =
        thermoMaterial.densityAndThermodynamics.x * thermoMaterial.heatCapacityAndConductivity.x;
    if (surfaceDepthDeltaTheta != 0.0) {
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, surfaceDepthDeltaTheta);
        addDoubleSingleFastMathSafe(cumulativeGeothermalHigh, cumulativeGeothermalLow, surfaceDepthDeltaTheta);
        subtractFastMathSafeSurfaceEnergyFromMantleGpu(
            surfaceDepthDeltaTheta,
            volumetricHeatCapacity,
            inverseUpperHeatCapacitySplit,
            mantleDeltaHigh,
            mantleDeltaLow
        );
    }
    basalGeothermalFluxOut = appliedExchangeJPerM2 / deltaSeconds;
}

// Slice 4.3 (#95): Explicit 3-layer separation (Chemical Crust / Mechanical Lithosphere / Asthenosphere),
// conserved-mass magmatic differentiation, crust age, and Airy + thermal isostatic topography (GPU-only authority, #112).
float computeCrustBulkDensityGpu(float4 diffDensityParams, float felsicFraction) {
    const float rhoMantle = max(diffDensityParams.x, 1000.0);
    const float rhoFelsic = max(diffDensityParams.z, 1000.0);
    const float f = clamp(felsicFraction, 0.0, 1.0);
    const float specificVolume = f / rhoFelsic + (1.0 - f) / rhoMantle;
    return 1.0 / max(specificVolume, 1.0e-12);
}

float computeAsthenosphereLog10ViscosityGpu(
    float4 diffDensityParams,
    float4 twoLayerParams,
    float4 rbPhysicsParams,
    float upperMantleTempKelvin
) {
    const float log10Ref = diffDensityParams.w;
    const float upperRefTemp = twoLayerParams.y;
    const float thetaFk = max(rbPhysicsParams.y, 1.0);
    const float deltaLog10 = -(upperMantleTempKelvin - upperRefTemp) / (thetaFk * 2.30258509);
    return clamp(log10Ref + deltaLog10, 18.0, 25.0);
}

// Dry upper-mantle peridotite isobaric equilibrium batch partial-melt fraction F(P, T_u) in [0, 1]
// following Katz, Spiegelman & Langmuir (2003, G3, §2.1 Eq. 2-10 & Table 2) at P = 3.5 GPa (~108 km
// upper-asthenosphere melting zone).
//
// Input temperature contract and latent heat accounting:
//   `upperMantleTemperatureKelvin` is the actual equilibrium in-situ upper-mantle temperature T_u [K]
//   (the same equilibrium temperature governing Frank-Kamenetskii olivine viscosity, Rayleigh-Benard
//   buoyancy, heat-pipe conductance, conductive flux, and crustal reworking), NOT an unmelted adiabatic
//   potential temperature T_p and NOT an enthalpy-equivalent temperature theta = T + F * L / c_p.
//   In Katz et al. (2003) §2.1, F(P, T) is a direct function of equilibrium temperature T satisfying
//   F(P, T_solidus) = 0 and F(P, T_liquidus) = 1. Latent heat of fusion (Delta S ~= 400 J/(kg*K),
//   McKenzie & Bickle 1988; Katz et al. 2003 §4) enters the isentropic decompression energy balance
//   relating T_p to equilibrium T along an ascending adiabat and must NOT be added to (T_liquidus - T_solidus)
//   when evaluating F(P, T_u). Surface magma fusion/crystallization latent heat is conserved separately
//   via fixed-grid total enthalpy theta = T + phi_m * L_f / c_p in PhaseEquilibriumCommon.slang.
//
// Katz et al. (2003) Table 2 constants evaluated at P = 3.5 GPa (X_H2O = 0, M_cpx = 0.15):
//   T_solidus(3.5 GPa)        = 1085.7 + 132.9*3.5 - 5.1*3.5^2 + 273.15 = 1761.525 K (1488.375 C)
//   T_liquidus_lherz(3.5 GPa) = 1475.0 +  80.0*3.5 - 3.2*3.5^2 + 273.15 = 1988.950 K (1715.800 C)
//   T_liquidus(3.5 GPa)       = 1780.0 +  45.0*3.5 - 2.0*3.5^2 + 273.15 = 2186.150 K (1913.000 C)
//   R_cpx(3.5 GPa)            = 0.5 + 0.08*3.5 = 0.78
//   F_cpx_out(3.5 GPa)        = M_cpx / R_cpx = 0.15 / 0.78 = 5/26 ~= 0.19230769
//   T_cpx_out(3.5 GPa)        = T_solidus + F_cpx_out^(2/3) * (T_liquidus_lherz - T_solidus)
//                             ~= 1837.295934 K (1564.145934 C)
//   Branch 1 (lherzolite, T_solidus < T_u <= T_cpx_out, beta_1 = 1.5):
//     F = ((T_u - T_solidus) / (T_liquidus_lherz - T_solidus))^(3/2)
//   Branch 2 (harzburgite after clinopyroxene exhaustion, T_cpx_out < T_u < T_liquidus, beta_2 = 1.5):
//     F = F_cpx_out + (1 - F_cpx_out) * ((T_u - T_cpx_out) / (T_liquidus - T_cpx_out))^(3/2)
float computeMantleExcessAboveSolidusKelvinGpu(
    float initialMantleTemperatureHighKelvin,
    float initialMantleTemperatureLowKelvin,
    float minimumMantleTemperatureKelvin,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow
) {
    // Katz et al. (2003, Table 2) dry peridotite solidus at P = 3.5 GPa:
    //   T_solidus = 1085.7 + 132.9*3.5 - 5.1*3.5^2 + 273.15 = 1761.525 K.
    // Fast-math-proof 1/32768 K integer-tick cancellation: for |T| >= 256 K, every IEEE-754 FP32 value
    // is an exact integer multiple of 2^-15 K, so converting both T_0 and delta_hi into 32-bit integer
    // ticks eliminates them completely from the final floating-point sum and prevents Metal/DXIL fast-math
    // reassociation from quantizing near-solidus excesses to 1 ULP of 1761.5 K (1.22e-4 K).
    const float clampedUpperTemperatureKelvin = max(
        initialMantleTemperatureHighKelvin + (initialMantleTemperatureLowKelvin + upperMantleDeltaHigh + upperMantleDeltaLow),
        minimumMantleTemperatureKelvin
    );
    if (clampedUpperTemperatureKelvin < 1760.0) {
        return -2.0;
    }
    if (clampedUpperTemperatureKelvin > 2188.0) {
        return 426.0;
    }
    const int dryPeridotiteSolidusTicks = 57721651;                 // floor(1761.525 * 32768)
    const float dryPeridotiteSolidusResidualKelvin = 0.000006103515625; // 0.2 / 32768 = 1761.525 - 57721651/32768
    const int initialTemperatureTicks = int(round(initialMantleTemperatureHighKelvin * 32768.0));
    const int deltaTemperatureTicks = int(round(upperMantleDeltaHigh * 32768.0));
    const int excessTemperatureTicks = (initialTemperatureTicks - dryPeridotiteSolidusTicks) + deltaTemperatureTicks;
    const float deltaSubTickResidualKelvin =
        (abs(upperMantleDeltaHigh) < 256.0)
            ? (upperMantleDeltaHigh - float(deltaTemperatureTicks) * (1.0 / 32768.0))
            : 0.0;
    return float(excessTemperatureTicks) * (1.0 / 32768.0) +
           ((initialMantleTemperatureLowKelvin + upperMantleDeltaLow) +
            deltaSubTickResidualKelvin - dryPeridotiteSolidusResidualKelvin);
}

float computeMantleBatchMeltFractionFromExcessGpu(float excessAboveSolidusKelvin) {
    if (excessAboveSolidusKelvin <= 0.0) {
        return 0.0;
    }
    const float liquidusExcessAboveSolidusKelvin = 424.625; // 2186.15 - 1761.525 K (exact)
    if (excessAboveSolidusKelvin >= liquidusExcessAboveSolidusKelvin) {
        return 1.0;
    }
    const float clinopyroxeneExhaustionMeltFraction = 5.0 / 26.0;
    const float clinopyroxeneExhaustionExcessKelvin = 75.770934050829; // T_cpx_out - T_solidus
    const float inverseLherzoliteSpanPerKelvin = 1.0 / 227.425;
    const float harzburgiteLiquidusSpanKelvin =
        liquidusExcessAboveSolidusKelvin - clinopyroxeneExhaustionExcessKelvin;
    const float inverseHarzburgiteSpanPerKelvin = 1.0 / harzburgiteLiquidusSpanKelvin;

    // SIMD-coherent branchless two-branch Katz et al. (2003) evaluation: zero warp divergence,
    // zero runtime divisions, and a single hardware sqrt across lherzolite and harzburgite regimes.
    const float4 lherzoliteBranchParameters = float4(
        0.0,
        inverseLherzoliteSpanPerKelvin,
        0.0,
        1.0
    );
    const float4 harzburgiteBranchParameters = float4(
        clinopyroxeneExhaustionExcessKelvin,
        inverseHarzburgiteSpanPerKelvin,
        clinopyroxeneExhaustionMeltFraction,
        1.0 - clinopyroxeneExhaustionMeltFraction
    );
    const bool isHarzburgiteBranch = (excessAboveSolidusKelvin > clinopyroxeneExhaustionExcessKelvin);
    const float4 branchParameters = select(
        bool4(isHarzburgiteBranch, isHarzburgiteBranch, isHarzburgiteBranch, isHarzburgiteBranch),
        harzburgiteBranchParameters,
        lherzoliteBranchParameters
    );

    const float normalizedTemperature = clamp(
        (excessAboveSolidusKelvin - branchParameters.x) * branchParameters.y,
        0.0,
        1.0
    );
    return branchParameters.z + branchParameters.w * (normalizedTemperature * sqrt(normalizedTemperature));
}

float computeMechanicalLithosphereThicknessGpu(
    float4 crustParams,
    float4 isostasyBoundsParams,
    float conductiveLidMeters,
    float chemicalCrustMeters,
    float surfaceTempKelvin,
    float upperMantleTempKelvin
) {
    const float safeLid = max(conductiveLidMeters, 0.0);
    const float safeChem = max(chemicalCrustMeters, 0.0);
    const float maxLith = max(crustParams.w, 1.0);
    const float lithIsotherm = isostasyBoundsParams.x;
    float thermalRigidDepth = 0.0;
    if (surfaceTempKelvin < lithIsotherm) {
        const float denom = max(upperMantleTempKelvin - surfaceTempKelvin, 50.0);
        const float isothermRatio = clamp((lithIsotherm - surfaceTempKelvin) / denom, 0.0, 1.5);
        thermalRigidDepth = safeLid * (1.0 + 0.35 * isothermRatio);
    }
    return clamp(max(safeChem, thermalRigidDepth), 0.0, maxLith);
}

void scaleDownNonNegativeDoubleSingleGpu(
    inout float valueHigh,
    inout float valueLow,
    float removalFraction
) {
    const float clampedFraction = clamp(removalFraction, 0.0, 1.0);
    if (clampedFraction >= 1.0) {
        valueHigh = 0.0;
        valueLow = 0.0;
        return;
    }
    if (clampedFraction <= 0.0) {
        return;
    }
    const float removalHigh = valueHigh * clampedFraction;
    const float removalLow = valueLow * clampedFraction;
    addDoubleSingleFastMathSafe(valueHigh, valueLow, -removalHigh);
    if (removalLow != 0.0) {
        addDoubleSingleFastMathSafe(valueHigh, valueLow, -removalLow);
    }
    if (valueHigh + valueLow <= 0.0) {
        valueHigh = 0.0;
        valueLow = 0.0;
    }
}

// Fast-math-safe downward-quantized FP32 crust mass addition (#95).
// Derives a single storable FP32 increment `actualAddedMassOut <= maximumExtractableMass` such that
// `newCrustMassOut == oldCrustMass + actualAddedMassOut` is stored directly into FP32 crust mass
// without fast-math `(a + b) - a -> b` folding and without round-to-nearest-even exceeding supply.
void computeQuantizedCrustMassAdditionGpu(
    float oldCrustMass,
    float maximumExtractableMass,
    out float newCrustMassOut,
    out float actualAddedMassOut
) {
    newCrustMassOut = oldCrustMass;
    actualAddedMassOut = 0.0;
    if (maximumExtractableMass <= 0.0) {
        return;
    }
    if (oldCrustMass <= 0.0) {
        newCrustMassOut = maximumExtractableMass;
        actualAddedMassOut = maximumExtractableMass;
        return;
    }
    const uint oldCrustMassBits = asuint(oldCrustMass);
    const int oldUnbiasedExponent = int((oldCrustMassBits >> 23u) & 255u) - 127;
    const float oldUnitInLastPlace = asfloat(uint(max(oldUnbiasedExponent - 23 + 127, 1)) << 23u);
    if (maximumExtractableMass < oldUnitInLastPlace) {
        return;
    }
    const float nextPowerOfTwo = asfloat(uint(min(oldUnbiasedExponent + 1 + 127, 254)) << 23u);
    const float headroomToNextBinade = nextPowerOfTwo - oldCrustMass;
    if (maximumExtractableMass <= headroomToNextBinade) {
        const float quantizedStepCount = floor(maximumExtractableMass / oldUnitInLastPlace);
        const float quantizedAddedMass = quantizedStepCount * oldUnitInLastPlace;
        if (quantizedAddedMass > 0.0) {
            newCrustMassOut = oldCrustMass + quantizedAddedMass;
            actualAddedMassOut = quantizedAddedMass;
        }
        return;
    }
    const float excessAboveNextPowerOfTwo = maximumExtractableMass - headroomToNextBinade;
    const float nextUnitInLastPlace = 2.0 * oldUnitInLastPlace;
    if (excessAboveNextPowerOfTwo <= oldCrustMass) {
        const float excessStepCount = floor(excessAboveNextPowerOfTwo / nextUnitInLastPlace);
        const float quantizedExcessMass = excessStepCount * nextUnitInLastPlace;
        const float candidateAddedMass = headroomToNextBinade + quantizedExcessMass;
        if (candidateAddedMass > 0.0 && candidateAddedMass <= maximumExtractableMass) {
            newCrustMassOut = nextPowerOfTwo + quantizedExcessMass;
            actualAddedMassOut = candidateAddedMass;
        }
        return;
    }
    const float rawSum = oldCrustMass + maximumExtractableMass;
    const uint rawSumBits = asuint(rawSum);
    const int sumUnbiasedExponent = int((rawSumBits >> 23u) & 255u) - 127;
    const float sumUnitInLastPlace = asfloat(uint(max(sumUnbiasedExponent - 23 + 127, 1)) << 23u);
    const float oldQuotient = floor(oldCrustMass / sumUnitInLastPlace) * sumUnitInLastPlace;
    const float oldRemainder = max(0.0, oldCrustMass - oldQuotient);
    const float extractQuotient = floor(maximumExtractableMass / sumUnitInLastPlace) * sumUnitInLastPlace;
    const float extractRemainder = max(0.0, maximumExtractableMass - extractQuotient);
    const float carryQuantum = ((oldRemainder + extractRemainder) >= sumUnitInLastPlace) ? sumUnitInLastPlace : 0.0;
    const float quantizedSum = oldQuotient + extractQuotient + carryQuantum;
    const float quantizedAddedMass = min(maximumExtractableMass, max(0.0, extractQuotient + (carryQuantum - oldRemainder)));
    if (quantizedSum > oldCrustMass && quantizedAddedMass > 0.0) {
        newCrustMassOut = quantizedSum;
        actualAddedMassOut = quantizedAddedMass;
    }
}

void advanceCrustalDifferentiationAndIsostasyGpu(
    float4 reservoirParams,
    float4 crustParams,
    float4 convectionParams,
    float4 twoLayerParams,
    float4 rbPhysicsParams,
    float4 diffDensityParams,
    float4 diffRateParams,
    float4 isostasyParams,
    float4 isostasyBoundsParams,
    float crustSolidusTempKelvin,
    float previousConductiveLidMeters,
    float updatedConductiveLidMeters,
    float surfaceTempKelvin,
    float surfaceSolidFraction,
    bool isRheologicallyLocked,
    float initialMantleTemperatureLowKelvin,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow,
    float replenishedUpperMantleFraction,
    float deltaSeconds,
    uint3 crustAgeDurationWords,
    inout float3 crustAndLithosphereState,
    inout uint3 crustAgeWords,
    inout float4 densityViscosityAndTopography,
    inout float4 massConservationState,
    inout float4 meltDepletionAndReplenishmentState,
    inout float2 replenishedMeltDepletionState,
    inout float bedrockElevationMeters,
    inout uint updatedMaterialIndex
) {
    const uint interiorFlags = uint(convectionParams.w + 0.5);
    const bool enableGeothermal = ((interiorFlags & 1u) != 0u);
    const bool enableDiffIsostasy = ((interiorFlags & 16u) != 0u);
    const bool isSilicate = (isostasyBoundsParams.z >= 0.0);

    const float upperMantleTemp = max(reservoirParams.x + (upperMantleDeltaHigh + upperMantleDeltaLow), reservoirParams.y);
    const float upperRefTemp = twoLayerParams.y;
    const float maxChemCrust = max(diffRateParams.z, 100.0);
    const float safeLid = max(updatedConductiveLidMeters, 0.0);
    const float initialMantleSourceMass = max(diffDensityParams.y, 1.0e6);
    const float initialMantleFelsicMass = 0.10 * initialMantleSourceMass;
    const float felsicPartitionD = 1.0 / 9.0; // Shaw (1970) bulk solid/melt partition coefficient D for incompatible felsic component

    // Shared mass/volume/composition authority (identical on CPU and GPU, #95): never destructively
    // clamp stored thickness on input; derive thickness strictly from authoritative crust mass & density.
    const float safeInputThickness = max(crustAndLithosphereState.x, 0.0);
    float felsicFrac = clamp(crustAndLithosphereState.y, 0.0, 1.0);
    const float initialRhoCrust = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
    float crustMass = (massConservationState.x > 0.0 || safeInputThickness <= 0.0)
        ? max(massConservationState.x, 0.0)
        : (safeInputThickness * initialRhoCrust);
    float chemCrust = crustMass / initialRhoCrust;
    float mantleSourceMassDelta = massConservationState.y;
    float cumulativeDelaminated = massConservationState.z;
    float mantleFelsicMassDelta = massConservationState.w;
    float upperMantleDepletedMeltMassHigh = meltDepletionAndReplenishmentState.x;
    float upperMantleDepletedMeltMassLow = meltDepletionAndReplenishmentState.y;
    if (upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow < 0.0) {
        upperMantleDepletedMeltMassHigh = crustMass;
        upperMantleDepletedMeltMassLow = 0.0;
    }
    float upperMantleReplenishedFertileFractionHigh = meltDepletionAndReplenishmentState.z;
    float upperMantleReplenishedFertileFractionLow = meltDepletionAndReplenishmentState.w;
    float upperMantleReplenishedDepletedMeltMassHigh = replenishedMeltDepletionState.x;
    float upperMantleReplenishedDepletedMeltMassLow = replenishedMeltDepletionState.y;
    if (upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow <= 0.0) {
        upperMantleReplenishedDepletedMeltMassHigh = 0.0;
        upperMantleReplenishedDepletedMeltMassLow = 0.0;
    }
    const float initialReplenishedFertileFraction =
        upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow;
    if (initialReplenishedFertileFraction <= 0.0) {
        upperMantleReplenishedFertileFractionHigh = 0.0;
        upperMantleReplenishedFertileFractionLow = 0.0;
        upperMantleReplenishedDepletedMeltMassHigh = 0.0;
        upperMantleReplenishedDepletedMeltMassLow = 0.0;
    } else if (initialReplenishedFertileFraction >= 1.0) {
        upperMantleReplenishedFertileFractionHigh = 1.0;
        upperMantleReplenishedFertileFractionLow = 0.0;
        upperMantleDepletedMeltMassHigh = 0.0;
        upperMantleDepletedMeltMassLow = 0.0;
    }

    const float asthLog10Vis = computeAsthenosphereLog10ViscosityGpu(
        diffDensityParams, twoLayerParams, rbPhysicsParams, upperMantleTemp
    );

    if (!enableGeothermal || !enableDiffIsostasy || !isSilicate) {
        const float lithThickness = computeMechanicalLithosphereThicknessGpu(
            crustParams, isostasyBoundsParams, safeLid, chemCrust, surfaceTempKelvin, upperMantleTemp
        );
        crustAndLithosphereState = float3(chemCrust, felsicFrac, lithThickness);
        densityViscosityAndTopography = float4(initialRhoCrust, asthLog10Vis, 0.0, densityViscosityAndTopography.w);
        massConservationState = float4(crustMass, mantleSourceMassDelta, cumulativeDelaminated, mantleFelsicMassDelta);
        meltDepletionAndReplenishmentState = float4(
            upperMantleDepletedMeltMassHigh,
            upperMantleDepletedMeltMassLow,
            upperMantleReplenishedFertileFractionHigh,
            upperMantleReplenishedFertileFractionLow
        );
        replenishedMeltDepletionState = float2(
            upperMantleReplenishedDepletedMeltMassHigh, upperMantleReplenishedDepletedMeltMassLow
        );
        return;
    }

    if (deltaSeconds > 0.0) {
        // Persist Rayleigh-Benard lower-mantle convective replenishment in authoritative two-pool upper-mantle
        // state before remelting/extraction so both retained fertile rock fraction and each pool's cumulative
        // depletion survive across subsequent steps and warming (#95):
        //   D_resident' = D_resident * (1 - f_upwell)
        //   D_replenished' = D_replenished * (1 - f_upwell)
        //   phi_replenished' = phi_replenished * (1 - f_upwell) + f_upwell
        const float clampedReplenishedFraction = clamp(replenishedUpperMantleFraction, 0.0, 1.0);
        if (clampedReplenishedFraction > 0.0) {
            scaleDownNonNegativeDoubleSingleGpu(
                upperMantleDepletedMeltMassHigh,
                upperMantleDepletedMeltMassLow,
                clampedReplenishedFraction
            );
            scaleDownNonNegativeDoubleSingleGpu(
                upperMantleReplenishedDepletedMeltMassHigh,
                upperMantleReplenishedDepletedMeltMassLow,
                clampedReplenishedFraction
            );

            const float remainingNonFertileFraction = max(
                0.0,
                (1.0 - upperMantleReplenishedFertileFractionHigh) - upperMantleReplenishedFertileFractionLow
            );
            const float fertileFractionIncrement = clampedReplenishedFraction * remainingNonFertileFraction;
            if (fertileFractionIncrement > 0.0) {
                addDoubleSingleFastMathSafe(
                    upperMantleReplenishedFertileFractionHigh,
                    upperMantleReplenishedFertileFractionLow,
                    fertileFractionIncrement
                );
                if (upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow >= 1.0) {
                    upperMantleReplenishedFertileFractionHigh = 1.0;
                    upperMantleReplenishedFertileFractionLow = 0.0;
                }
            }
        }

        const float rhoMantleEndmember = max(diffDensityParams.x, 1000.0);
        const float rhoFelsicEndmember = max(diffDensityParams.z, 1000.0);
        const float lidGrowth = max(0.0, safeLid - max(previousConductiveLidMeters, 0.0));
        const float primaryExtractMeters = isRheologicallyLocked ? (clamp(diffRateParams.x, 0.0, 1.0) * lidGrowth) : 0.0;

        float volcanicExtractMeters = 0.0;
        const float plumeExcess = max(0.0, upperMantleTemp - upperRefTemp);
        if (plumeExcess > 0.0 && diffRateParams.y > 0.0) {
            const float normThick = min(chemCrust / maxChemCrust, 1.0);
            const float capTrans = max(0.0, 1.0 - normThick * normThick);
            const float rawRate = diffRateParams.y * (plumeExcess / 100.0) * capTrans;
            volcanicExtractMeters = min(rawRate * deltaSeconds, max(0.0, maxChemCrust - chemCrust - primaryExtractMeters));
        }

        const bool activeRemelt = (!isRheologicallyLocked && surfaceTempKelvin > crustSolidusTempKelvin && crustMass > 0.0);
        if (activeRemelt && volcanicExtractMeters <= 0.0) {
            const float remeltDecay = computeOneMinusExpMinusXGpu(deltaSeconds / 1.57788e9); // 50 yr
            const float requestedReturnMass = (0.5 * remeltDecay) * crustMass;
            const float newCrustMass = max(0.0, crustMass - requestedReturnMass);
            const float returnedMass = max(0.0, crustMass - newCrustMass);
            const float returnedFelsicMass = returnedMass * felsicFrac;
            crustMass = newCrustMass;
            mantleSourceMassDelta += returnedMass;
            mantleFelsicMassDelta += returnedFelsicMass;
            if (returnedMass > 0.0) {
                const float currentResidentDepletedMass =
                    max(0.0, upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow);
                const float currentReplenishedDepletedMass =
                    max(0.0, upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow);
                const float totalDepletedMass = currentResidentDepletedMass + currentReplenishedDepletedMass;
                if (totalDepletedMass > 0.0) {
                    float residentReturnMass = 0.0;
                    float replenishedReturnMass = 0.0;
                    if (currentResidentDepletedMass <= 0.0) {
                        replenishedReturnMass = returnedMass;
                    } else if (currentReplenishedDepletedMass <= 0.0) {
                        residentReturnMass = returnedMass;
                    } else {
                        replenishedReturnMass = returnedMass * (currentReplenishedDepletedMass / totalDepletedMass);
                        residentReturnMass = returnedMass - replenishedReturnMass;
                    }
                    if (residentReturnMass > 0.0) {
                        addDoubleSingleFastMathSafe(
                            upperMantleDepletedMeltMassHigh,
                            upperMantleDepletedMeltMassLow,
                            -residentReturnMass
                        );
                        if (upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow <= 0.0) {
                            upperMantleDepletedMeltMassHigh = 0.0;
                            upperMantleDepletedMeltMassLow = 0.0;
                        }
                    }
                    if (replenishedReturnMass > 0.0) {
                        addDoubleSingleFastMathSafe(
                            upperMantleReplenishedDepletedMeltMassHigh,
                            upperMantleReplenishedDepletedMeltMassLow,
                            -replenishedReturnMass
                        );
                        if (upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow <= 0.0) {
                            upperMantleReplenishedDepletedMeltMassHigh = 0.0;
                            upperMantleReplenishedDepletedMeltMassLow = 0.0;
                        }
                    }
                }
            }
            chemCrust = crustMass / initialRhoCrust;
        }

        const float totalExtractMeters = max(0.0, primaryExtractMeters + volcanicExtractMeters);
        const float excessAboveSolidusKelvin = computeMantleExcessAboveSolidusKelvinGpu(
            reservoirParams.x,
            initialMantleTemperatureLowKelvin,
            reservoirParams.y,
            upperMantleDeltaHigh,
            upperMantleDeltaLow
        );
        const float batchMeltFraction =
            (totalExtractMeters > 0.0) ? computeMantleBatchMeltFractionFromExcessGpu(excessAboveSolidusKelvin) : 0.0;
        if (totalExtractMeters > 0.0 && batchMeltFraction > 0.0) {
            const float availableMantleMass = max(0.0, initialMantleSourceMass + mantleSourceMassDelta);
            const float totalColumnSilicateMass = max(
                0.0,
                initialMantleSourceMass + (mantleSourceMassDelta + crustMass)
            );
            // Physical Katz et al. (2003, §2.1) equilibrium melt-supply upper bound over the persisted
            // two-pool upper-mantle source state (resident depleted fraction 1 - phi_replenished with
            // cumulative depletion D_resident, plus replenished lower-mantle fraction phi_replenished with
            // its own cumulative depletion D_replenished):
            //   M_avail = min(
            //       max(0, F * (1 - phi_replenished) * M_col - D_resident) +
            //       max(0, F * phi_replenished * M_col - D_replenished),
            //       M_source
            //   ).
            const float currentReplenishedFertileFraction = clamp(
                upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow,
                0.0,
                1.0
            );
            const float residentColumnFraction = max(
                0.0,
                (1.0 - upperMantleReplenishedFertileFractionHigh) - upperMantleReplenishedFertileFractionLow
            );
            const float residentEquilibriumMeltPotential =
                batchMeltFraction * (residentColumnFraction * totalColumnSilicateMass);
            const float residentEquilibriumMeltMass = max(
                0.0,
                (residentEquilibriumMeltPotential - upperMantleDepletedMeltMassHigh) -
                    upperMantleDepletedMeltMassLow
            );
            const float replenishedEquilibriumMeltPotential =
                batchMeltFraction * (currentReplenishedFertileFraction * totalColumnSilicateMass);
            const float replenishedEquilibriumMeltMass = max(
                0.0,
                (replenishedEquilibriumMeltPotential - upperMantleReplenishedDepletedMeltMassHigh) -
                    upperMantleReplenishedDepletedMeltMassLow
            );
            const float combinedEquilibriumMeltMass =
                residentEquilibriumMeltMass + replenishedEquilibriumMeltMass;
            const float availableMeltMass = min(combinedEquilibriumMeltMass, availableMantleMass);
            const float availableMantleFelsicMass = clamp(
                initialMantleFelsicMass + mantleFelsicMassDelta,
                0.0,
                availableMantleMass
            );
            const float availableMantleUltramaficMass = max(0.0, availableMantleMass - availableMantleFelsicMass);
            const float mantleFelsicFrac =
                (availableMantleMass > 1.0e-6) ? (availableMantleFelsicMass / availableMantleMass) : 0.0;
            // Shaw (1970) Eq. (11) equilibrium batch melting: C_liquid = C_source / (F + D * (1 - F)),
            // where F = F(3.5 GPa, T_u) is the Katz et al. (2003) two-branch dry peridotite batch melt
            // fraction (F = 0 at/below solidus 1761.525 K; F = 1 at/above liquidus 2186.15 K, yielding
            // C_liquid = C_source identically at complete melting), independent of C_source and step size.
            const float extractFelsicTarget = (mantleFelsicFrac > 0.0)
                ? clamp(
                      mantleFelsicFrac / (batchMeltFraction + felsicPartitionD * (1.0 - batchMeltFraction)),
                      0.0,
                      1.0
                  )
                : 0.0;
            const float rhoExtractTarget = computeCrustBulkDensityGpu(diffDensityParams, extractFelsicTarget);
            const float remainingCapMeters = max(0.0, maxChemCrust - chemCrust);
            const float cappedExtractMeters = min(totalExtractMeters, remainingCapMeters);
            float extractedMass = min(cappedExtractMeters * rhoExtractTarget, availableMeltMass);
            if (extractedMass > 0.0) {
                const float minFelsicMass = max(0.0, extractedMass - availableMantleUltramaficMass);
                const float maxFelsicMass = min(extractedMass, availableMantleFelsicMass);
                float extractedFelsicMass = clamp(
                    extractedMass * extractFelsicTarget,
                    minFelsicMass,
                    maxFelsicMass
                );
                const float addedThicknessMeters =
                    extractedFelsicMass / rhoFelsicEndmember + (extractedMass - extractedFelsicMass) / rhoMantleEndmember;
                if (addedThicknessMeters > remainingCapMeters && addedThicknessMeters > 1.0e-6) {
                    const float volScale = remainingCapMeters / addedThicknessMeters;
                    extractedMass *= volScale;
                    extractedFelsicMass *= volScale;
                }
                if (extractedMass > 0.0) {
                    const float oldCrustMass = crustMass;
                    float newCrustMass = oldCrustMass;
                    float actualAddedMass = 0.0;
                    computeQuantizedCrustMassAdditionGpu(
                        oldCrustMass,
                        extractedMass,
                        newCrustMass,
                        actualAddedMass
                    );
                    if (actualAddedMass > 0.0) {
                        const float scaledFelsicMass = extractedFelsicMass * (actualAddedMass / extractedMass);
                        const float actualMinFelsic = max(0.0, actualAddedMass - availableMantleUltramaficMass);
                        const float actualMaxFelsic = min(actualAddedMass, availableMantleFelsicMass);
                        const float targetAddedFelsic = clamp(scaledFelsicMass, actualMinFelsic, actualMaxFelsic);
                        const float newFelsicFrac = clamp(
                            felsicFrac + (targetAddedFelsic - actualAddedMass * felsicFrac) / newCrustMass,
                            0.0,
                            1.0
                        );
                        // Exact cancellation-free FP32 crust felsic delta matching (newCrustMass, newFelsicFrac).
                        const float recordedFelsicDelta = clamp(
                            actualAddedMass * felsicFrac + newCrustMass * (newFelsicFrac - felsicFrac),
                            actualMinFelsic,
                            actualMaxFelsic
                        );
                        const float survivingFraction = oldCrustMass / newCrustMass;
                        crustAgeWords = retainCrustAgeFractionGpu(
                            addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords), survivingFraction
                        );
                        crustMass = newCrustMass;
                        felsicFrac = newFelsicFrac;
                        mantleSourceMassDelta -= actualAddedMass;
                        mantleFelsicMassDelta -= recordedFelsicDelta;
                        // Record exact cumulative melt depletion per pool from the single stored FP32 crust
                        // mass increment while keeping each pool strictly within its equilibrium supply (#95):
                        //   D_resident'' = D_resident' + residentAddedMass
                        //   D_replenished'' = D_replenished' + replenishedAddedMass
                        //   residentAddedMass + replenishedAddedMass == actualAddedMass
                        float residentAddedMass = 0.0;
                        float replenishedAddedMass = 0.0;
                        if (residentEquilibriumMeltMass <= 0.0) {
                            replenishedAddedMass = actualAddedMass;
                        } else if (replenishedEquilibriumMeltMass <= 0.0) {
                            residentAddedMass = actualAddedMass;
                        } else if (combinedEquilibriumMeltMass > 0.0) {
                            const float replenishedShare =
                                replenishedEquilibriumMeltMass / combinedEquilibriumMeltMass;
                            const float minimumReplenishedAddedMass =
                                max(0.0, actualAddedMass - residentEquilibriumMeltMass);
                            const float maximumReplenishedAddedMass =
                                min(actualAddedMass, replenishedEquilibriumMeltMass);
                            replenishedAddedMass = clamp(
                                actualAddedMass * replenishedShare,
                                minimumReplenishedAddedMass,
                                maximumReplenishedAddedMass
                            );
                            residentAddedMass = max(0.0, actualAddedMass - replenishedAddedMass);
                        } else {
                            residentAddedMass = actualAddedMass;
                        }
                        if (residentAddedMass > 0.0) {
                            addDoubleSingleFastMathSafe(
                                upperMantleDepletedMeltMassHigh,
                                upperMantleDepletedMeltMassLow,
                                residentAddedMass
                            );
                        }
                        if (replenishedAddedMass > 0.0) {
                            addDoubleSingleFastMathSafe(
                                upperMantleReplenishedDepletedMeltMassHigh,
                                upperMantleReplenishedDepletedMeltMassLow,
                                replenishedAddedMass
                            );
                        }
                    } else if (isRheologicallyLocked) {
                        crustAgeWords = addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords);
                    }
                } else if (isRheologicallyLocked) {
                    crustAgeWords = addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords);
                }
            } else if (isRheologicallyLocked) {
                crustAgeWords = addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords);
            }
        } else if (isRheologicallyLocked) {
            crustAgeWords = addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords);
        } else {
            crustAgeWords = uint3(0u);
        }

        const float preReworkRho = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
        chemCrust = crustMass / preReworkRho;

        if (chemCrust >= diffRateParams.w && upperMantleTemp > isostasyParams.x && isostasyParams.y > 0.0 && felsicFrac > 1.0e-6) {
            const float thermalDrive = clamp((upperMantleTemp - isostasyParams.x) / 150.0, 0.0, 3.0);
            const float thicknessDrive = clamp((chemCrust - diffRateParams.w) / 6000.0, 0.15, 2.0);
            const float reworkFactor = computeOneMinusExpMinusXGpu(
                (deltaSeconds / isostasyParams.y) * thermalDrive * thicknessDrive
            );
            if (felsicFrac < 0.85) {
                const float updatedFelsic = felsicFrac + reworkFactor * (0.85 - felsicFrac);
                const float conservedFelsicMass = crustMass * felsicFrac;
                const float reworkedCrustMass = conservedFelsicMass / updatedFelsic;
                const float delaminatedMass = max(0.0, crustMass - reworkedCrustMass);
                if (delaminatedMass > 0.0 && reworkedCrustMass > 0.0) {
                    const float quantizedFelsic = clamp(conservedFelsicMass / reworkedCrustMass, felsicFrac, 0.85);
                    const float felsicResidual =
                        reworkedCrustMass * (quantizedFelsic - felsicFrac) - delaminatedMass * felsicFrac;
                    crustMass = reworkedCrustMass;
                    mantleSourceMassDelta += delaminatedMass;
                    cumulativeDelaminated += delaminatedMass;
                    mantleFelsicMassDelta -= felsicResidual;
                    felsicFrac = quantizedFelsic;
                }
            }
        }
    }

    const float rhoCrust = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
    chemCrust = crustMass / rhoCrust;
    const float lithThickness = computeMechanicalLithosphereThicknessGpu(
        crustParams, isostasyBoundsParams, safeLid, chemCrust, surfaceTempKelvin, upperMantleTemp
    );
    const float rhoMantle = max(diffDensityParams.x, 1000.0);
    const float alphaM = max(isostasyParams.w, 0.0);

    const float airyChemElev = chemCrust * ((rhoMantle - rhoCrust) / rhoMantle);
    const float dynamicSwell = alphaM * max(isostasyParams.z, 0.0) * (upperMantleTemp - upperRefTemp);
    const float thermalSubsidence = alphaM * lithThickness * 0.5 * max(0.0, upperRefTemp - surfaceTempKelvin);
    const float previousAppliedIsostaticElevationMeters = densityViscosityAndTopography.w;
    const float equilibriumIsostaticElevationMeters = airyChemElev + dynamicSwell - thermalSubsidence;
    const float maximumReliefMeters = max(isostasyBoundsParams.y, 100.0);
    const float previousBedrockElevationMeters = bedrockElevationMeters;
    bedrockElevationMeters = clamp(
        previousBedrockElevationMeters +
            (equilibriumIsostaticElevationMeters - previousAppliedIsostaticElevationMeters),
        -maximumReliefMeters,
        maximumReliefMeters
    );
    // Keep bedrock minus the applied offset invariant when isostasy meets either relief bound.
    const float appliedIsostaticElevationMeters = previousAppliedIsostaticElevationMeters +
        (bedrockElevationMeters - previousBedrockElevationMeters);

    if (isRheologicallyLocked) {
        if (chemCrust >= 2000.0 && felsicFrac >= 0.70 && isostasyBoundsParams.w >= 0.0) {
            updatedMaterialIndex = uint(isostasyBoundsParams.w + 0.5);
        } else if (chemCrust >= 400.0 && felsicFrac >= 0.30 && isostasyBoundsParams.z >= 0.0) {
            updatedMaterialIndex = uint(isostasyBoundsParams.z + 0.5);
        }
    }

    crustAndLithosphereState = float3(chemCrust, felsicFrac, lithThickness);
    densityViscosityAndTopography = float4(rhoCrust, asthLog10Vis, dynamicSwell, appliedIsostaticElevationMeters);
    massConservationState = float4(crustMass, mantleSourceMassDelta, cumulativeDelaminated, mantleFelsicMassDelta);
    meltDepletionAndReplenishmentState = float4(
        upperMantleDepletedMeltMassHigh,
        upperMantleDepletedMeltMassLow,
        upperMantleReplenishedFertileFractionHigh,
        upperMantleReplenishedFertileFractionLow
    );
    replenishedMeltDepletionState = float2(
        upperMantleReplenishedDepletedMeltMassHigh, upperMantleReplenishedDepletedMeltMassLow
    );
}
