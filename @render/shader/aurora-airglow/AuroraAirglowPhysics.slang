// Cohesive physically-based polar aurora borealis/australis and mesopause night-sky airglow emission model
// (303 lines; single shared physics header coupling geomagnetic dipole projection, folded ribbons, Lawlor & Genetti
// 2011 427.8/557.7/630.0 nm altitude profiles, van Rhijn 1921 92 km airglow, and surface/orbital shell integrators).
// References: Lawlor & Genetti (2011); Broadfoot & Kendall (1968); van Rhijn (1921); Feldstein (1963); Starkov (1994)
// (docs/credits.md).
#pragma once

#include "world/PlanetaryRayGeometry.slang"

// Concentric upper-atmosphere emission shell [88 km, 310 km] spanning N2+ 427.8 nm (90-115 km),
// mesopause airglow (~92 km), O I 557.7 nm (95-165 km), and collisionally quenched O I 630.0 nm (170-310 km).
static const float auroraInnerAltitudeMeters = 88000.0;
static const float auroraOuterAltitudeMeters = 310000.0;
static const float airglowMesopauseAltitudeMeters = 92000.0;

// CIE 1931 monochromatic line chromaticities projected through Rec.2020 -> ITU-R BT.2087 gamut-safe linear Rec.709
// (peak-normalized) for N2+ 1NG 427.8 nm violet-blue, O I 557.7 nm emerald green, and O I 630.0 nm crimson red.
static const float3 auroraNitrogenVioletChromaticity = float3(0.32, 0.04, 1.00);
static const float3 auroraOxygenEmeraldChromaticity = float3(0.10, 1.00, 0.28);
static const float3 auroraOxygenCrimsonChromaticity = float3(1.00, 0.05, 0.14);
static const float3 airglowMesopauseChromaticity = float3(0.42, 0.72, 0.38);

// Gently tilted geomagnetic dipole axis (~7.5 deg from spin north +Y) for eccentric polar ovals in both hemispheres.
static const float3 geomagneticNorthDipoleUnit = float3(0.0996, 0.9918, -0.0797);

float hashAuroraLattice2(float2 cellCoordinate) {
    const float3 hashTriple = frac(float3(cellCoordinate.xyx) * 0.1031);
    const float dotOffset = dot(hashTriple, hashTriple.yzx + 33.33);
    return frac((hashTriple.x + hashTriple.y) * dotOffset);
}

float evaluateSmoothAuroraNoise2(float2 coordinate) {
    const float2 cellIndex = floor(coordinate);
    const float2 fraction = coordinate - cellIndex;
    const float2 smoothFraction = fraction * fraction * (3.0 - 2.0 * fraction);
    const float sample00 = hashAuroraLattice2(cellIndex);
    const float sample10 = hashAuroraLattice2(cellIndex + float2(1.0, 0.0));
    const float sample01 = hashAuroraLattice2(cellIndex + float2(0.0, 1.0));
    const float sample11 = hashAuroraLattice2(cellIndex + float2(1.0, 1.0));
    return lerp(lerp(sample00, sample10, smoothFraction.x), lerp(sample01, sample11, smoothFraction.x),
                smoothFraction.y);
}

float evaluateAuroraFractionalBrownianNoise2(float2 coordinate) {
    float value = 0.0;
    float amplitude = 0.55;
    float2 samplePoint = coordinate;
    for (int octaveIndex = 0; octaveIndex < 3; ++octaveIndex) {
        value += amplitude * evaluateSmoothAuroraNoise2(samplePoint);
        samplePoint = float2(samplePoint.x * 1.72 - samplePoint.y * 1.18,
                             samplePoint.x * 1.18 + samplePoint.y * 1.72) +
                      float2(13.7, 7.3);
        amplitude *= 0.48;
    }
    return value;
}

// Builds a continuous stereographic projection around the nearest geomagnetic pole (north or south) so curtains
// meander smoothly across 0/360 longitude with zero polar pinch or dateline seam.
float2 projectUnitDirectionToGeomagneticPolarPlane(float3 sampleDirectionUnit, out float absoluteGeomagneticLatitude) {
    const float dipoleDot = clamp(dot(sampleDirectionUnit, geomagneticNorthDipoleUnit), -1.0, 1.0);
    const float hemisphereSign = dipoleDot >= 0.0 ? 1.0 : -1.0;
    absoluteGeomagneticLatitude = asin(abs(dipoleDot));
    const float3 poleAxis = geomagneticNorthDipoleUnit * hemisphereSign;
    const float3 polarTangentEast = normalize(cross(float3(0.0, 0.0, 1.0), poleAxis));
    const float3 polarTangentMeridian = cross(poleAxis, polarTangentEast);
    const float3 tangentComponent = sampleDirectionUnit - poleAxis * dot(sampleDirectionUnit, poleAxis);
    return float2(dot(tangentComponent, polarTangentEast), dot(tangentComponent, polarTangentMeridian));
}

// Evaluates volumetric aurora spectral emission (linear HDR radiance per meter) at a 3D point in the upper atmosphere.
// Field-aligned rays depend solely on sampleDirectionUnit so curtains stretch naturally along magnetic field lines.
float3 evaluateAuroraVolumetricEmissionPerMeter(
    float3 sampleDirectionUnit, float altitudeMeters, float altitudeScale, float3 sunDirectionUnit,
    float elapsedSeconds, float globalEmissionScale
) {
    const float scaledAltitudeKilometers = altitudeMeters / max(altitudeScale * 1000.0, 100.0);
    if (scaledAltitudeKilometers < 88.0 || scaledAltitudeKilometers > 312.0) {
        return float3(0.0, 0.0, 0.0);
    }

    float absoluteGeomagneticLatitude = 0.0;
    const float2 polarPlane = projectUnitDirectionToGeomagneticPolarPlane(sampleDirectionUnit,
                                                                         absoluteGeomagneticLatitude);

    // Eccentric Feldstein (1963) / Starkov (1994) oval: expanded equatorward to ~66.5 deg at geomagnetic midnight
    // and contracted poleward to ~75.0 deg on the sunlit dayside.
    const float sunPolarDot = dot(sampleDirectionUnit, sunDirectionUnit);
    const float midnightWeight = saturate(0.5 - 0.5 * sunPolarDot);
    const float ovalCenterLatitudeRadians = lerp(1.309, 1.160, midnightWeight);
    const float ovalHalfWidthRadians = lerp(0.085, 0.118, midnightWeight);
    const float latitudeDeviation = (absoluteGeomagneticLatitude - ovalCenterLatitudeRadians) / ovalHalfWidthRadians;
    if (abs(latitudeDeviation) > 3.6) {
        return float3(0.0, 0.0, 0.0);
    }
    const float ovalEnvelope = exp(-0.5 * latitudeDeviation * latitudeDeviation);

    // Local solar illumination gate: aurora emerges smoothly through nautical twilight [-7 deg, -0.6 deg].
    const float twilightVisibility = 1.0 - smoothstep(-0.12, -0.01, sunPolarDot);
    if (twilightVisibility <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }

    // Sweeping organic Feldstein-Starkov substorm ribbons warped smoothly in seamless polar-plane coordinates
    // (zero dateline seam, zero periodic zebra rings) with magnetic-field-aligned vertical ray striations.
    const float slowDrift = elapsedSeconds * 0.022;
    const float curtainRipplePhase = elapsedSeconds * 0.16;
    const float polarRadius = length(polarPlane);
    const float ovalCenterRadius = cos(ovalCenterLatitudeRadians);
    const float2 warpCoordinate = polarPlane * 6.2;
    const float2 smoothWarp = float2(
        evaluateAuroraFractionalBrownianNoise2(warpCoordinate + float2(slowDrift, -slowDrift * 0.7)) - 0.5,
        evaluateAuroraFractionalBrownianNoise2(warpCoordinate + float2(-slowDrift * 0.6, slowDrift * 0.8) +
                                               float2(7.3, 4.1)) -
            0.5);
    const float2 detailWarp = float2(
        evaluateSmoothAuroraNoise2(polarPlane * 15.5 + smoothWarp * 2.4 + float2(curtainRipplePhase * 0.22, 0.0)) - 0.5,
        evaluateSmoothAuroraNoise2(polarPlane * 15.5 + smoothWarp * 2.4 + float2(3.7, -curtainRipplePhase * 0.18)) - 0.5);

    const float primarySignedOffset = (polarRadius - ovalCenterRadius) + 0.088 * smoothWarp.x + 0.026 * detailWarp.x;
    const float primaryRibbon = exp(-pow(abs(primarySignedOffset) / 0.0085, 1.70));

    const float secondarySignedOffset =
        (polarRadius - (ovalCenterRadius - 0.052)) + 0.095 * smoothWarp.y - 0.028 * detailWarp.y;
    const float secondaryRibbon = 0.82 * exp(-pow(abs(secondarySignedOffset) / 0.0075, 1.65));

    const float tertiarySignedOffset =
        (polarRadius - (ovalCenterRadius + 0.044)) - 0.072 * smoothWarp.y + 0.024 * detailWarp.x;
    const float tertiaryRibbon = 0.62 * exp(-pow(abs(tertiarySignedOffset) / 0.0065, 1.65));

    // Crisp field-aligned vertical ray striations (high-frequency magnetic-zenith pillars drifting along each fold).
    const float2 rayCoordinate = polarPlane * 84.0 + smoothWarp * 9.5;
    const float rayStriationPrimary =
        0.22 +
        0.78 * pow(evaluateSmoothAuroraNoise2(rayCoordinate + float2(curtainRipplePhase, -curtainRipplePhase * 0.45)),
                   1.85);
    const float rayStriationFine =
        0.48 +
        0.52 * pow(evaluateSmoothAuroraNoise2(rayCoordinate * 2.1 - float2(curtainRipplePhase * 1.4, curtainRipplePhase * 0.6)),
                   1.40);
    const float diffuseAuroralVeil =
        0.014 * ovalEnvelope * evaluateSmoothAuroraNoise2(polarPlane * 9.5 + smoothWarp * 1.8);
    const float activeRibbonField =
        (primaryRibbon + secondaryRibbon + tertiaryRibbon) * rayStriationPrimary * rayStriationFine;
    const float curtainField = saturate(activeRibbonField * 1.55 + diffuseAuroralVeil);
    if (curtainField <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }

    // Lawlor & Genetti (2011) altitude-stratified emission profiles:
    // - 427.8 nm N2+ 1NG violet-blue lower fringe (90-115 km, peak 98 km, strongest in intense precipitating folds).
    const float nitrogenRise = smoothstep(90.0, 97.5, scaledAltitudeKilometers);
    const float nitrogenDecay = exp(-max(scaledAltitudeKilometers - 97.5, 0.0) / 8.5);
    const float nitrogenProfile = nitrogenRise * nitrogenDecay * pow(saturate(activeRibbonField * 1.65), 1.40);

    // - 557.7 nm O I emerald green dominant main curtain (94-175 km, peak 114 km).
    const float emeraldRise = smoothstep(94.0, 108.0, scaledAltitudeKilometers);
    const float emeraldDecay = exp(-max(scaledAltitudeKilometers - 108.0, 0.0) / 28.0);
    const float emeraldProfile = emeraldRise * emeraldDecay * curtainField;

    // - 630.0 nm O I crimson red upper crown (quenched by collisions below 165 km, rising softly above active arcs).
    const float crimsonRise = smoothstep(160.0, 212.0, scaledAltitudeKilometers);
    const float crimsonDecay = exp(-max(scaledAltitudeKilometers - 220.0, 0.0) / 48.0);
    const float crimsonProfile = crimsonRise * crimsonDecay * pow(saturate(activeRibbonField * 1.30), 0.90);

    const float3 spectralLineEmission =
        auroraNitrogenVioletChromaticity * (3.40 * nitrogenProfile) +
        auroraOxygenEmeraldChromaticity * (3.30 * emeraldProfile) +
        auroraOxygenCrimsonChromaticity * (0.48 * crimsonProfile);

    // Scale volumetric density into calibrated physical linear HDR radiance per meter of optical path through shell.
    const float normalizationPerMeter = 4.2e-6 / max(altitudeScale, 0.25);
    return spectralLineEmission * (ovalEnvelope * twilightVisibility * globalEmissionScale * normalizationPerMeter);
}

// Helper computing unit observer up from rayFrame without passing an extra redundant parameter.
float3 computeRayFrameObserverUpUnit(PlanetaryRayFrame rayFrame, float3 viewDirectionUnit) {
    const float3 observerPositionMeters = rayFrame.closestPointMeters + viewDirectionUnit * rayFrame.observerProjectionMeters;
    return observerPositionMeters / max(rayFrame.observerRadiusMeters, 1.0);
}

// Integrates volumetric upper-atmosphere aurora emission across concentric spherical-shell ray spans.
float3 integrateAuroraShellEmissionAlongSpans(
    PlanetaryRayFrame rayFrame, ConcentricShellRaySpans spans, float3 viewDirectionUnit, float planetRadiusMeters,
    float altitudeScale, float3 sunDirectionUnit, float elapsedSeconds, float globalEmissionScale,
    float jitterFraction, int stepCount
) {
    if (!spans.valid || stepCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    const float stepMeters = spans.totalSpanMeters / float(stepCount);
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const float distanceAlongSpan = (float(stepIndex) + jitterFraction) * stepMeters;
        const float rayCoordinate = (spans.hasSecondSpan && distanceAlongSpan > spans.firstSpanMeters)
            ? (spans.secondEntryMeters + (distanceAlongSpan - spans.firstSpanMeters))
            : (spans.firstEntryMeters + distanceAlongSpan);
        const float3 samplePositionMeters = rayFrame.closestPointMeters + viewDirectionUnit * rayCoordinate;
        const float sampleRadiusMeters = max(length(samplePositionMeters), 1.0);
        const float3 sampleDirectionUnit = samplePositionMeters / sampleRadiusMeters;
        const float sampleAltitudeMeters = max(sampleRadiusMeters - planetRadiusMeters, 0.0);
        accumulatedRadiance +=
            evaluateAuroraVolumetricEmissionPerMeter(sampleDirectionUnit, sampleAltitudeMeters, altitudeScale,
                                                     sunDirectionUnit, elapsedSeconds, globalEmissionScale) *
            stepMeters;
    }
    return accumulatedRadiance;
}

// Full surface-perspective spherical-shell raymarch across [R + 88 km, R + 310 km] with jittered integration
// plus analytical van Rhijn 92 km mesopause airglow.
float3 evaluateSurfaceAuroraAndAirglowAlongRay(
    float3 observerPositionMeters, float3 viewDirectionUnit, float planetRadiusMeters, float occluderRadiusMeters,
    float scaleHeightMeters, float3 sunDirectionUnit, float elapsedSeconds, float globalEmissionScale,
    float jitterFraction, int stepCount
) {
    if (globalEmissionScale <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(occluderRadiusMeters, rayFrame.observerRadiusMeters);
    const bool occludedBySolidPlanet = (rayFrame.observerProjectionMeters < 0.0) &&
        (rayFrame.impactDistanceSquared < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    if (occludedBySolidPlanet) {
        return float3(0.0, 0.0, 0.0);
    }

    const float altitudeScale = clamp(scaleHeightMeters / 8400.0, 0.40, 2.00);
    const float innerRadiusMeters = planetRadiusMeters + auroraInnerAltitudeMeters * altitudeScale;
    const float outerRadiusMeters = planetRadiusMeters + auroraOuterAltitudeMeters * altitudeScale;
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        rayFrame, effectiveOccluderRadiusMeters, innerRadiusMeters, outerRadiusMeters, 3200000.0);

    float3 accumulatedRadiance = integrateAuroraShellEmissionAlongSpans(
        rayFrame, spans, viewDirectionUnit, planetRadiusMeters, altitudeScale, sunDirectionUnit, elapsedSeconds,
        globalEmissionScale, jitterFraction, stepCount);

    // Analytical 92 km mesopause van Rhijn night-sky airglow.
    const float airglowRadiusMeters = planetRadiusMeters + airglowMesopauseAltitudeMeters * altitudeScale;
    const float shellDiscriminant = airglowRadiusMeters * airglowRadiusMeters - rayFrame.impactDistanceSquared;
    if (shellDiscriminant > 0.0) {
        const float intersectionRayMeters = max(rayFrame.observerProjectionMeters, sqrt(shellDiscriminant));
        const float3 shellPointMeters = rayFrame.closestPointMeters + viewDirectionUnit * intersectionRayMeters;
        const float3 shellDirectionUnit = normalize(shellPointMeters);
        // Geometric Earth shadow reaches the 92 km mesopause near -9.7 deg solar depression; fade airglow in cleanly
        // below civil twilight (-4.6 deg -> -10.3 deg) so cobalt blue-hour skies stay uncontaminated.
        const float localNightWeight = 1.0 - smoothstep(-0.18, -0.08, dot(shellDirectionUnit, sunDirectionUnit));
        if (localNightWeight > 1.0e-4) {
            const float3 observerUpUnit = computeRayFrameObserverUpUnit(rayFrame, viewDirectionUnit);
            const float zenithCosine = saturate(dot(observerUpUnit, viewDirectionUnit));
            const float sineSquared = max(1.0 - zenithCosine * zenithCosine, 0.0);
            const float radiusRatio = planetRadiusMeters / max(airglowRadiusMeters, planetRadiusMeters + 1.0);
            const float vanRhijnFactor = min(rsqrt(max(1.0 - radiusRatio * radiusRatio * sineSquared, 0.034)), 5.4);
            const float gravityWavePhase = dot(shellDirectionUnit.xz, float2(42.0, 31.0)) + elapsedSeconds * 0.05;
            const float gravityWaveModulation = 0.88 + 0.12 * sin(gravityWavePhase);
            accumulatedRadiance += airglowMesopauseChromaticity *
                (0.0012 * vanRhijnFactor * gravityWaveModulation * localNightWeight * globalEmissionScale);
        }
    }

    return accumulatedRadiance;
}

// Lightweight orbital-perspective shell integration for ThermalGlobe.frag displaying both polar auroral ovals
// and the razor-thin 92 km nightside mesopause airglow limb halo from space.
float3 evaluateOrbitalAuroraAndAirglowAlongRay(
    float3 observerPositionMeters, float3 viewDirectionUnit, float planetRadiusMeters, float scaleHeightMeters,
    float3 sunDirectionUnit, float elapsedSeconds, float globalEmissionScale
) {
    if (globalEmissionScale <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float altitudeScale = clamp(scaleHeightMeters / 8400.0, 0.40, 2.00);
    const float innerRadiusMeters = planetRadiusMeters + auroraInnerAltitudeMeters * altitudeScale;
    const float outerRadiusMeters = planetRadiusMeters + auroraOuterAltitudeMeters * altitudeScale;
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        rayFrame, planetRadiusMeters, innerRadiusMeters, outerRadiusMeters, 2.0e8);
    if (!spans.valid) {
        return float3(0.0, 0.0, 0.0);
    }

    float3 accumulatedRadiance = integrateAuroraShellEmissionAlongSpans(
        rayFrame, spans, viewDirectionUnit, planetRadiusMeters, altitudeScale, sunDirectionUnit, elapsedSeconds,
        globalEmissionScale, 0.5, 8);

    // Thin nightside mesopause limb glow (~92 km tangent altitude seen clearly from orbit against dark space).
    const float closestAltitudeMeters = sqrt(max(rayFrame.impactDistanceSquared, 0.0)) - planetRadiusMeters;
    if (rayFrame.observerProjectionMeters < 0.0 && closestAltitudeMeters > 0.0) {
        const float limbDeviationKilometers =
            (closestAltitudeMeters / max(altitudeScale * 1000.0, 100.0)) - 92.0;
        const float limbShellProfile = exp(-0.5 * (limbDeviationKilometers * limbDeviationKilometers) / (14.0 * 14.0));
        if (limbShellProfile > 1.0e-3) {
            const float3 tangentDirectionUnit = normalize(rayFrame.closestPointMeters);
            const float localNightWeight = 1.0 - smoothstep(-0.18, -0.06, dot(tangentDirectionUnit, sunDirectionUnit));
            accumulatedRadiance +=
                airglowMesopauseChromaticity * (0.045 * limbShellProfile * localNightWeight * globalEmissionScale);
        }
    }

    return accumulatedRadiance;
}
