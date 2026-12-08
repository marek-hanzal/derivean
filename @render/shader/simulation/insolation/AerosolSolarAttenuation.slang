#pragma once

// Broadband Beer-Lambert shortwave attenuation by 2-layer suspended atmospheric tracers
// (Robock 2000; Timmreck 2012; docs/world-authority.md; docs/planetary-atmosphere.md #385).
// Matches @simulation/src/planet/atmosphere/fn/AtmosphereTracerContract.cpp, including
// exact identity transmittance == 1.0 at zero optical depth and paneled 8-point Gauss-Legendre
// time-averaged transmittance over decaying multi-decade macro-steps.

float computeAtmosphereTracerOpticalDepthGpu(
    float lowerLayerSuspendedTracerMassKilogramsPerSquareMeter,
    float upperLayerSuspendedTracerMassKilogramsPerSquareMeter,
    float lowerLayerShortwaveExtinctionCrossSection,
    float upperLayerShortwaveExtinctionCrossSection
) {
    const float lowerMass = max(lowerLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    const float upperMass = max(upperLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    const float lowerExtinction = max(lowerLayerShortwaveExtinctionCrossSection, 0.0);
    const float upperExtinction = max(upperLayerShortwaveExtinctionCrossSection, 0.0);
    return lowerExtinction * lowerMass + upperExtinction * upperMass;
}

float computeBeerLambertSolarTransmittanceGpu(
    float opticalDepth,
    float maximumOpticalDepth
) {
    if (opticalDepth <= 0.0) {
        return 1.0;
    }
    const float ceiling = max(maximumOpticalDepth, 0.0);
    const float clampedOpticalDepth = (ceiling > 0.0) ? min(opticalDepth, ceiling) : opticalDepth;
    return exp(-clampedOpticalDepth);
}

float applyBeerLambertSolarAttenuationGpu(
    float incidentSolarFluxWattsPerSquareMeter,
    float solarTransmittance
) {
    if (solarTransmittance >= 1.0) {
        return incidentSolarFluxWattsPerSquareMeter;
    }
    return incidentSolarFluxWattsPerSquareMeter * max(solarTransmittance, 0.0);
}

float evaluateDecayingTracerTransmittanceAtNormalizedTimeGpu(
    float lowerInitialOpticalDepth,
    float lowerDecayRatio,
    float upperInitialOpticalDepth,
    float upperDecayRatio,
    float maximumOpticalDepth,
    float normalizedTime
) {
    const float lowerExponent = lowerDecayRatio * normalizedTime;
    const float upperExponent = upperDecayRatio * normalizedTime;
    const float lowerOpticalDepth =
        (lowerInitialOpticalDepth > 0.0 && lowerExponent < 80.0)
            ? (lowerInitialOpticalDepth * exp(-lowerExponent))
            : 0.0;
    const float upperOpticalDepth =
        (upperInitialOpticalDepth > 0.0 && upperExponent < 80.0)
            ? (upperInitialOpticalDepth * exp(-upperExponent))
            : 0.0;
    return computeBeerLambertSolarTransmittanceGpu(lowerOpticalDepth + upperOpticalDepth, maximumOpticalDepth);
}

void insertTracerTransmittancePanelKnotGpu(
    inout float knots[6],
    inout uint knotCount,
    float candidateKnot
) {
    if (candidateKnot <= 1.0e-6 || candidateKnot >= 1.0 - 1.0e-6 || knotCount >= 6u) {
        return;
    }
    knots[knotCount] = candidateKnot;
    knotCount += 1u;
}

float computeTimeAveragedBeerLambertSolarTransmittanceGpu(
    float initialLowerLayerSuspendedMass,
    float initialUpperLayerSuspendedMass,
    float lowerShortwaveExtinctionCrossSection,
    float upperShortwaveExtinctionCrossSection,
    float lowerSedimentationTimescaleSeconds,
    float upperRemovalTimescaleSeconds,
    float maximumOpticalDepth,
    float intervalDurationSeconds
) {
    const float lowerInitialOpticalDepth =
        max(lowerShortwaveExtinctionCrossSection, 0.0) * max(initialLowerLayerSuspendedMass, 0.0);
    const float upperInitialOpticalDepth =
        max(upperShortwaveExtinctionCrossSection, 0.0) * max(initialUpperLayerSuspendedMass, 0.0);
    const float totalInitialOpticalDepth = lowerInitialOpticalDepth + upperInitialOpticalDepth;
    if (totalInitialOpticalDepth <= 0.0) {
        return 1.0;
    }

    const float clampedMaximumOpticalDepth = max(maximumOpticalDepth, 0.0);
    if (intervalDurationSeconds <= 0.0) {
        return computeBeerLambertSolarTransmittanceGpu(totalInitialOpticalDepth, clampedMaximumOpticalDepth);
    }

    const float lowerDecayRatio = (lowerInitialOpticalDepth > 0.0 && lowerSedimentationTimescaleSeconds > 0.0)
        ? (intervalDurationSeconds / lowerSedimentationTimescaleSeconds)
        : 0.0;
    const float upperDecayRatio = (upperInitialOpticalDepth > 0.0 && upperRemovalTimescaleSeconds > 0.0)
        ? (intervalDurationSeconds / upperRemovalTimescaleSeconds)
        : 0.0;
    if (lowerDecayRatio <= 0.0 && upperDecayRatio <= 0.0) {
        return computeBeerLambertSolarTransmittanceGpu(totalInitialOpticalDepth, clampedMaximumOpticalDepth);
    }

    float knots[6] = { 0.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
    uint knotCount = 2u;
    if (lowerInitialOpticalDepth > 0.0 && lowerDecayRatio > 4.0) {
        const float lowerTransitionLog = (lowerInitialOpticalDepth > 1.0) ? log(lowerInitialOpticalDepth) : 0.0;
        if (lowerInitialOpticalDepth > 4.0) {
            insertTracerTransmittancePanelKnotGpu(knots, knotCount, lowerTransitionLog / lowerDecayRatio);
        }
        insertTracerTransmittancePanelKnotGpu(knots, knotCount, (lowerTransitionLog + 8.0) / lowerDecayRatio);
    }
    if (upperInitialOpticalDepth > 0.0 && upperDecayRatio > 4.0) {
        const float upperTransitionLog = (upperInitialOpticalDepth > 1.0) ? log(upperInitialOpticalDepth) : 0.0;
        if (upperInitialOpticalDepth > 4.0) {
            insertTracerTransmittancePanelKnotGpu(knots, knotCount, upperTransitionLog / upperDecayRatio);
        }
        insertTracerTransmittancePanelKnotGpu(knots, knotCount, (upperTransitionLog + 8.0) / upperDecayRatio);
    }

    // Insertion-sort up to 6 knots in ascending order.
    for (uint sortIndex = 1u; sortIndex < knotCount; ++sortIndex) {
        const float keyKnot = knots[sortIndex];
        uint insertPosition = sortIndex;
        while (insertPosition > 0u && knots[insertPosition - 1u] > keyKnot) {
            knots[insertPosition] = knots[insertPosition - 1u];
            insertPosition -= 1u;
        }
        knots[insertPosition] = keyKnot;
    }

    // Symmetric 8-point Gauss-Legendre positive nodes and weights on [-1, 1] (Abramowitz & Stegun 1964 Table 25.4).
    const float positiveNodes[4] = { 0.18343464, 0.52553241, 0.79666648, 0.96028986 };
    const float positiveWeights[4] = { 0.36268378, 0.31370665, 0.22238103, 0.10122854 };

    float integratedTransmittance = 0.0;
    for (uint panelIndex = 0u; panelIndex + 1u < knotCount; ++panelIndex) {
        const float panelStart = knots[panelIndex];
        const float panelEnd = knots[panelIndex + 1u];
        const float panelWidth = panelEnd - panelStart;
        if (panelWidth <= 1.0e-7) {
            continue;
        }
        const float panelMidpoint = 0.5 * (panelStart + panelEnd);
        const float panelHalfWidth = 0.5 * panelWidth;
        float panelIntegral = 0.0;
        for (uint nodeIndex = 0u; nodeIndex < 4u; ++nodeIndex) {
            const float offset = panelHalfWidth * positiveNodes[nodeIndex];
            const float sampleMinus = evaluateDecayingTracerTransmittanceAtNormalizedTimeGpu(
                lowerInitialOpticalDepth, lowerDecayRatio, upperInitialOpticalDepth, upperDecayRatio,
                clampedMaximumOpticalDepth, panelMidpoint - offset
            );
            const float samplePlus = evaluateDecayingTracerTransmittanceAtNormalizedTimeGpu(
                lowerInitialOpticalDepth, lowerDecayRatio, upperInitialOpticalDepth, upperDecayRatio,
                clampedMaximumOpticalDepth, panelMidpoint + offset
            );
            panelIntegral += positiveWeights[nodeIndex] * (sampleMinus + samplePlus);
        }
        integratedTransmittance += panelHalfWidth * panelIntegral;
    }
    return clamp(integratedTransmittance, 0.0, 1.0);
}
