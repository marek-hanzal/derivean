#pragma once

// Pure-analytical 3D physical K-corona electron density [m^-3] with zero external data or texture fetches.
// Combines Saito, Poland & Munro (1977) + Saito (1970) equatorial/streamer radial profiles, Cranmer (2009)
// polar coronal-hole and polar-plume density contrast, and the Banaszkiewicz, Axford & McKenzie (1998)
// Dipole-Quadrupole-Current-Sheet (DQCS) analytic magnetic flux function (see docs/credits.md).

struct AnalyticalCoronalRadialState {
    float radius;
    float inverseRadius;
    float inverseRadiusCubed;
    float streamerBaselineDensity;
    float coronalHoleBaselineDensity;
    float concavePinch;
    float inverseLatitudeHalfWidth;
    float azimuthalFocus;
    float radialStalkContrast;
    float filamentWeight;
    float polarRadialDecay;
    float archCenterBlend;
    float innerCavityMask;
    float outerBoundaryFade;
};

AnalyticalCoronalRadialState evaluateAnalyticalCoronalRadialState(float inverseRadius, float maximumCoronaRadius) {
    AnalyticalCoronalRadialState state;
    const float clampedInverseRadius = clamp(inverseRadius, 1.0e-5, 1.0 - 1.0e-5);
    const float radius = rcp(clampedInverseRadius);
    state.radius = radius;
    state.inverseRadius = clampedInverseRadius;

    // Saito, Poland & Munro (1977) + Saito (1970) radial baselines [m^-3] evaluated with pure sqrt/mul
    // (exponents 2.125 vs 2.14 and 6.125 vs 6.13 agree within 2% across [1.05, 5.4] solar radii).
    const float inverseRadiusSquared = clampedInverseRadius * clampedInverseRadius;
    const float inverseRadiusFourth = inverseRadiusSquared * inverseRadiusSquared;
    const float inverseRadiusSixth = inverseRadiusFourth * inverseRadiusSquared;
    const float inverseRadiusSixteenth =
        inverseRadiusFourth * inverseRadiusFourth * inverseRadiusFourth * inverseRadiusFourth;
    const float inverseRadiusEighthRoot = sqrt(sqrt(sqrt(clampedInverseRadius)));
    const float inverseRadiusPowerTwoPointOne = inverseRadiusSquared * inverseRadiusEighthRoot;
    const float inverseRadiusPowerSixPointOne = inverseRadiusSixth * inverseRadiusEighthRoot;

    state.inverseRadiusCubed = inverseRadiusSquared * clampedInverseRadius;
    state.streamerBaselineDensity = 3.09e14 * inverseRadiusSixteenth +
        1.68e14 * inverseRadiusPowerSixPointOne + 1.36e12 * inverseRadiusPowerTwoPointOne;
    state.coronalHoleBaselineDensity = 0.52e14 * inverseRadiusSixteenth +
        0.10e14 * inverseRadiusPowerSixPointOne + 0.13e12 * inverseRadiusPowerTwoPointOne;

    const float concavePinch = smoothstep(1.06, 2.40, radius);
    const float outerPinch = smoothstep(2.05, 4.65, radius);
    const float stalkLatitudeHalfWidth = lerp(0.22, 0.042, concavePinch) * lerp(1.0, 0.72, outerPinch);
    state.concavePinch = concavePinch;
    state.inverseLatitudeHalfWidth = rcp(stalkLatitudeHalfWidth);
    state.azimuthalFocus = lerp(4.6, 10.6, concavePinch);
    // Slow-wind streamer stalk density retains ~12-16x contrast over quiet equatorial background across 3..5 solar radii.
    state.radialStalkContrast = lerp(1.10, 16.5, smoothstep(1.24, 3.25, radius));
    state.filamentWeight = smoothstep(1.04, 1.16, radius) * (1.0 - smoothstep(4.1, 5.3, radius));

    const float polarRadialOffset = max(0.0, radius - 1.05);
    state.polarRadialDecay = rcp(1.0 + 0.58 * polarRadialOffset + 0.28 * polarRadialOffset * polarRadialOffset) *
        (1.0 - smoothstep(2.8, 4.1, radius));
    state.archCenterBlend = smoothstep(1.05, 1.82, radius);
    state.innerCavityMask = smoothstep(1.06, 1.32, radius);
    const float safeMaximumCoronaRadius = max(maximumCoronaRadius, 1.0e-3);
    state.outerBoundaryFade = 1.0 - smoothstep(safeMaximumCoronaRadius * 0.74, safeMaximumCoronaRadius, radius);
    return state;
}

// Banaszkiewicz, Axford & McKenzie (1998) DQCS analytic solar magnetic field flux function
// (canonical solar-minimum parameters: dipole = 1.789, quadrupole = 1.5, sheetStrength = 1.0, sheetScale = 1.538).
// Iso-contours trace closed helmet-streamer loops (flux > 0.6502) and curving open polar field lines (flux < 0.6502).
float evaluateCoronalMagneticFluxFunction(float radius, float inverseRadius, float inverseRadiusCubed,
    float cosineLatitude, float absoluteSineLatitude) {
    static const float dipoleMoment = 1.789;
    static const float quadrupoleMoment = 1.5;
    static const float currentSheetStrength = 1.0;
    static const float currentSheetScale = 1.538;
    const float cosineSquared = cosineLatitude * cosineLatitude;
    const float dipoleFlux = dipoleMoment * cosineSquared * inverseRadius;
    const float quadrupoleFlux =
        (0.375 * quadrupoleMoment) * cosineSquared * inverseRadiusCubed * (4.0 - 5.0 * cosineSquared);
    const float shiftedAxial = radius * absoluteSineLatitude + currentSheetScale;
    const float cylindricalRadius = radius * cosineLatitude;
    const float currentSheetFlux = (currentSheetStrength / currentSheetScale) *
        (1.0 - shiftedAxial * rsqrt(shiftedAxial * shiftedAxial + cylindricalRadius * cylindricalRadius));
    return max(0.0, dipoleFlux + quadrupoleFlux + currentSheetFlux);
}

float evaluateCompactPlumeKernel(float2 footpointOffset, float inverseSquaredRadius) {
    const float radialWeight = max(0.0, 1.0 - dot(footpointOffset, footpointOffset) * inverseSquaredRadius);
    return radialWeight * radialWeight * radialWeight;
}

// Curved polar magnetic plumes / brushes (Cranmer 2009) mapped onto the singularity-free polar-cap footpoint disk
// so every plume curves strictly along Banaszkiewicz (1998) open DQCS dipole field lines without pole pinching.
float evaluatePolarMagneticPlumeFactor(float3 magneticUnit, float fluxCoordinate, float coronalFlux,
    float inverseHorizontal, float polarRadialDecay) {
    if (polarRadialDecay <= 0.002) {
        return 0.0;
    }
    const float polarHoleEnvelope = 1.0 - smoothstep(0.38, 0.63, coronalFlux);
    if (polarHoleEnvelope <= 0.001) {
        return 0.0;
    }
    const float2 polarFootpoint = float2(magneticUnit.x, magneticUnit.y) * (fluxCoordinate * inverseHorizontal);
    const bool northernHemisphere = magneticUnit.z >= 0.0;

    static const float4 northernPlumes[9] = {
        float4( 0.11,  0.09, 56.0, 0.96),
        float4(-0.16,  0.11, 58.0, 0.92),
        float4( 0.03, -0.19, 54.0, 0.88),
        float4( 0.29,  0.14, 50.0, 1.06),
        float4(-0.31, -0.13, 48.0, 1.00),
        float4(-0.10,  0.33, 52.0, 0.96),
        float4( 0.25, -0.28, 50.0, 0.92),
        float4(-0.43,  0.20, 44.0, 0.94),
        float4( 0.44, -0.05, 46.0, 0.90),
    };
    static const float4 southernPlumes[9] = {
        float4(-0.10, -0.12, 56.0, 0.94),
        float4( 0.17, -0.07, 54.0, 0.98),
        float4(-0.05,  0.20, 58.0, 0.90),
        float4(-0.28, -0.19, 48.0, 1.04),
        float4( 0.32,  0.14, 50.0, 0.98),
        float4( 0.12, -0.34, 52.0, 0.94),
        float4(-0.26,  0.26, 50.0, 0.90),
        float4( 0.43, -0.18, 44.0, 0.92),
        float4(-0.44,  0.04, 46.0, 0.88),
    };

    float plumeAccumulation = 0.0;
    for (uint plumeIndex = 0u; plumeIndex < 9u; ++plumeIndex) {
        const float4 plume = northernHemisphere ? northernPlumes[plumeIndex] : southernPlumes[plumeIndex];
        plumeAccumulation += plume.w * evaluateCompactPlumeKernel(polarFootpoint - plume.xy, plume.z);
    }

    const float fineBrushWave = 0.5 + 0.5 * sin(polarFootpoint.x * 38.0 + polarFootpoint.y * 23.0) *
        cos(polarFootpoint.x * 21.0 - polarFootpoint.y * 41.0);
    return polarHoleEnvelope * polarRadialDecay * (plumeAccumulation + 0.34 * fineBrushWave);
}

float evaluateStreamerProfileBell(float normalizedOffset) {
    const float squared = normalizedOffset * normalizedOffset;
    return rcp(1.0 + 0.55 * squared + 0.24 * squared * squared);
}

float3 rotateHeliographicToCoronalMagneticFrame(float3 heliographicVector) {
    // 14-degree tilted magnetic dipole rotating rigidly in Carrington heliographic coordinates.
    static const float dipoleTiltCosine = 0.9702957;
    static const float dipoleTiltSine = 0.2419219;
    return float3(
        heliographicVector.x * dipoleTiltCosine - heliographicVector.z * dipoleTiltSine,
        heliographicVector.y,
        heliographicVector.x * dipoleTiltSine + heliographicVector.z * dipoleTiltCosine
    );
}

float evaluateAnalyticalPhysicalCoronalDensityInMagneticFrame(float3 magneticPosition,
    AnalyticalCoronalRadialState radial) {
    const float3 magneticUnit = magneticPosition * radial.inverseRadius;

    const float horizontalLengthSquared = magneticUnit.x * magneticUnit.x + magneticUnit.y * magneticUnit.y;
    const float inverseHorizontal = horizontalLengthSquared > 1.0e-8 ? rsqrt(horizontalLengthSquared) : 0.0;
    const float cosineLongitude = magneticUnit.x * inverseHorizontal;
    const float sineLongitude = magneticUnit.y * inverseHorizontal;
    const float cosineDoubleLongitude = cosineLongitude * cosineLongitude - sineLongitude * sineLongitude;
    const float sineDoubleLongitude = 2.0 * sineLongitude * cosineLongitude;

    // Warped heliospheric current sheet vanishing smoothly at the dipole poles.
    const float currentSheetWarpSine =
        0.15 * (cosineLongitude * 0.88 + sineLongitude * 0.47) +
        0.11 * (cosineDoubleLongitude * 0.45 - sineDoubleLongitude * 0.89);
    const float sheetSineOffset = clamp(magneticUnit.z - currentSheetWarpSine * horizontalLengthSquared, -1.0, 1.0);
    const float sheetCosineLatitude = sqrt(max(0.0, 1.0 - sheetSineOffset * sheetSineOffset));
    const float sheetAbsoluteSineLatitude = abs(sheetSineOffset);

    const float coronalFlux = evaluateCoronalMagneticFluxFunction(
        radial.radius, radial.inverseRadius, radial.inverseRadiusCubed, sheetCosineLatitude, sheetAbsoluteSineLatitude);
    const float fluxCoordinate = sqrt(coronalFlux);

    // Closed-loop gothic helmet dome governed by the DQCS separatrix (flux = 0.6502).
    const float closedLoopDome = smoothstep(0.55, 0.79, coronalFlux);
    const float archCuspDistance = (coronalFlux - 0.74) * 5.6;
    const float archShellHighlight = 1.0 + 0.54 * rcp(1.0 + archCuspDistance * archCuspDistance) -
        0.28 * smoothstep(1.00, 1.30, coronalFlux) * radial.innerCavityMask;

    // Six staggered asymmetric 3D helmet streamers around the Carrington sphere so every viewing azimuth
    // presents 3-4 sculpted helmet streamers separated by dark coronal-hole valleys.
    static const float4 helmetStreamers[6] = {
        float4( 0.951,  0.309,  0.14, 1.54),
        float4( 0.829, -0.559, -0.37, 1.34),
        float4(-0.914,  0.407,  0.34, 1.44),
        float4(-0.946, -0.326, -0.11, 1.58),
        float4( 0.139,  0.990, -0.22, 1.42),
        float4(-0.156, -0.988,  0.29, 1.30),
    };
    static const float streamerReachRadii[6] = { 5.4, 4.7, 5.1, 5.4, 5.2, 4.8 };

    float streamerEnvelope = 0.0;
    float stalkCoreAccumulation = 0.0;
    float dominantLatitudePhase = 0.0;
    const float warpBlend = 0.28 * currentSheetWarpSine * (1.0 - radial.concavePinch);
    const float archLatitudeScale = lerp(0.52, 1.0, radial.archCenterBlend);
    for (uint streamerIndex = 0u; streamerIndex < 6u; ++streamerIndex) {
        const float4 lobe = helmetStreamers[streamerIndex];
        const float alignment = cosineLongitude * lobe.x + sineLongitude * lobe.y;
        if (alignment > 0.34) {
            const float azimuthalDelta = max(0.0, 1.0 - alignment);
            const float focusedDelta = azimuthalDelta * radial.azimuthalFocus;
            const float azimuthalWeight = rcp(1.0 + focusedDelta + 0.65 * focusedDelta * focusedDelta);
            const float curvedLatitudeCenter = lobe.z * archLatitudeScale + warpBlend;
            const float latitudeDelta = (magneticUnit.z - curvedLatitudeCenter) * radial.inverseLatitudeHalfWidth;
            const float crossSection = evaluateStreamerProfileBell(latitudeDelta);
            const float reachRadius = streamerReachRadii[streamerIndex];
            const float reachFade = 1.0 - smoothstep(reachRadius * 0.68, reachRadius, radial.radius);
            const float lobeWeight = azimuthalWeight * crossSection * lobe.w;
            streamerEnvelope += lobeWeight * (0.34 + 0.66 * closedLoopDome);
            stalkCoreAccumulation += lobeWeight * reachFade;
            dominantLatitudePhase += lobeWeight * latitudeDelta;
        }
    }

    const float thinCurrentSheetFloor =
        0.12 * evaluateStreamerProfileBell(sheetSineOffset * (radial.inverseLatitudeHalfWidth * 0.85));
    const float helmetBeltFactor = saturate(0.10 * closedLoopDome + thinCurrentSheetFloor + 0.95 * streamerEnvelope);
    const float stalkBoost = 1.0 + radial.radialStalkContrast * saturate(stalkCoreAccumulation * 0.82);

    // Coherent magnetic field-line striations curving along constant-flux arches and streamer flanks.
    const float gentleAzimuthalTwist = cosineLongitude * 1.10 + sineLongitude * 0.80;
    const float fineAzimuthalTwist = cosineDoubleLongitude * 1.65 - sineDoubleLongitude * 1.35;
    const float fieldAlignedWave =
        0.56 * sin(fluxCoordinate * 30.0 + gentleAzimuthalTwist) +
        0.44 * sin(fluxCoordinate * 54.0 + dominantLatitudePhase * 2.8 - fineAzimuthalTwist + 1.1);
    const float filamentModulation = 1.0 + 0.58 * radial.filamentWeight * fieldAlignedWave;

    const float polarPlumeBoost = 1.0 + 5.8 * evaluatePolarMagneticPlumeFactor(
        magneticUnit, fluxCoordinate, coronalFlux, inverseHorizontal, radial.polarRadialDecay);
    const float holeDensityWithPlumes = radial.coronalHoleBaselineDensity * polarPlumeBoost;
    const float structuredStreamerDensity =
        radial.streamerBaselineDensity * archShellHighlight * stalkBoost * filamentModulation;

    const float combinedDensity = lerp(holeDensityWithPlumes, structuredStreamerDensity, helmetBeltFactor);
    return max(0.0, combinedDensity * radial.outerBoundaryFade);
}
