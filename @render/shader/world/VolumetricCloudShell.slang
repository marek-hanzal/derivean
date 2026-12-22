// Cohesive seamless 3D spherical volumetric cloud shell (970 lines): pairs orbit-to-surface coherent Coriolis-sheared
// planetary macro weather fields (265-980 km) with two hardware-mipmapped tileable 3D Perlin-Worley GPU volumes —
// macro-warped multi-scale shape (64^3, 7 mips, 30 km repeat / 468.75 m texels) and fine Worley cauliflower detail
// (64^3, 7 mips, 3.2 km repeat / 50 m texels) sampled in distortion-free 3D Cartesian planetary meters (zero pole
// singularity, zero mid-latitude tilt, zero horizon tiling). Uses 24-step near-focused geometric raymarching with
// step-adaptive Hoskins (2014) isotropic spatial hash dither (zero overhead grain, zero horizon slicing), dome-tapered
// cumulus silhouettes, strictly monotonic step-Nyquist hardware LOD (capped at MIP 3.85 to preserve distant mesoscale
// banks), monotonic Schneider-Vos (2015) cauliflower erosion (zero halo rings), branchless 2-tap L1-cached macro Sun
// light-marching + 1-tap directional cauliflower detail relief shadowing, 4-octave Wrenninge (2013) multi-scattering
// phase + Beer-Powder silver lining, 2-tap physical Moon-lit night clouds, full Beer-Lambert transmittance down to
// 1e-7, dual-crossing s = 0 U-span split for C0 continuity across all four concentric shell boundaries, magma-ocean
// belly underglow, and orbital 3D globe cloud deck & parallax cloud shadows — strictly driven by authoritative H2O /
// silicate condensate uniforms.
// References: Perlin (2002); Worley (1996); Jarzynski & Olano (2020); Henyey & Greenstein (1941); Wrenninge (2012,
// 2013); Hoskins (2014); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "world/AtmosphericOpticalUniforms.slang"
#include "world/SkyAtmosphericShell.slang"

struct VolumetricCloudSample {
    float3 radiance;
    float transmittance;
    float meanHitDistanceMeters;
    bool hitCloudDeck;
};

struct OrbitalCloudDeckSample {
    float3 radiance;
    float opacity;
};

struct ActiveCloudSpanState {
    float2 startShearRotation;
    float2 endShearRotation;
    float macroStart;
    float macroMidpoint;
    float macroEnd;
    float3 startSunlight;
    float3 endSunlight;
    bool hasPossibleClouds;
};

static const float volumetricCloudShapeRepeatMeters = 30000.0;
static const float volumetricCloudShapeInverseRepeatPerMeter = 1.0 / volumetricCloudShapeRepeatMeters;
static const float volumetricCloudShapeTexelMeters = volumetricCloudShapeRepeatMeters / 64.0;
static const float volumetricCloudDetailRepeatMeters = 3200.0;
static const float volumetricCloudDetailInverseRepeatPerMeter = 1.0 / volumetricCloudDetailRepeatMeters;
static const float volumetricCloudDetailTexelMeters = volumetricCloudDetailRepeatMeters / 64.0;

float cloudHash31(float3 latticePoint) {
    const float dotValue = dot(latticePoint, float3(127.1, 311.7, 74.7));
    return frac(sin(dotValue) * 43758.5453123);
}

// Macro-scale / cirrus 3D cubic value noise (evaluated only 2-4x per pixel, preserving orbit-to-surface & cirrus map).
float evaluateCloudValueNoise3D(float3 coordinates) {
    const float3 cellIndex = floor(coordinates);
    const float3 localFraction = coordinates - cellIndex;
    const float3 smoothFraction = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float4 cornersLowZ = float4(
        cloudHash31(cellIndex + float3(0.0, 0.0, 0.0)),
        cloudHash31(cellIndex + float3(1.0, 0.0, 0.0)),
        cloudHash31(cellIndex + float3(0.0, 1.0, 0.0)),
        cloudHash31(cellIndex + float3(1.0, 1.0, 0.0))
    );
    const float4 cornersHighZ = float4(
        cloudHash31(cellIndex + float3(0.0, 0.0, 1.0)),
        cloudHash31(cellIndex + float3(1.0, 0.0, 1.0)),
        cloudHash31(cellIndex + float3(0.0, 1.0, 1.0)),
        cloudHash31(cellIndex + float3(1.0, 1.0, 1.0))
    );
    const float4 interpolatedZ = lerp(cornersLowZ, cornersHighZ, smoothFraction.z);
    const float2 interpolatedY = lerp(interpolatedZ.xy, interpolatedZ.zw, smoothFraction.y);
    return lerp(interpolatedY.x, interpolatedY.y, smoothFraction.x);
}

// Keep standard cumulus coverage curve on [0, 0.90] and smoothly close residual clear-sky pinholes toward 0.0
// as planetary overcast approaches 100% (1.0), shared identically across surface and orbital cloud decks.
float evaluateCloudCoverageThreshold(float cloudCoverage) {
    const float clampedCoverage = saturate(cloudCoverage);
    return lerp(0.86, 0.18, clampedCoverage) - 0.18 * smoothstep(0.90, 1.0, clampedCoverage);
}

// Gentle Coriolis zonal wind shear around the planetary spin axis (+Y) with zero pole singularity.
float3 rotateDirectionAroundSpinAxis(float3 vectorToRotate, float cosineShear, float sineShear) {
    return float3(
        vectorToRotate.x * cosineShear - vectorToRotate.z * sineShear,
        vectorToRotate.y,
        vectorToRotate.x * sineShear + vectorToRotate.z * cosineShear
    );
}

float3 applyCloudCoriolisShear(float3 unitSphereDirection) {
    const float shearAngle = 0.16 * sin(unitSphereDirection.y * 5.2);
    return rotateDirectionAroundSpinAxis(unitSphereDirection, cos(shearAngle), sin(shearAngle));
}

// Seamless orbit-to-surface coherent 2-octave macro planetary weather field (cyclones + regional storm fronts).
float sampleCloudMacroField(float3 shearedDirection) {
    const float macroCyclone = evaluateCloudValueNoise3D(shearedDirection * 6.5 + float3(1.7, 3.1, 2.3));
    const float3 warpOffset = float3(macroCyclone - 0.5, 0.5 - macroCyclone, macroCyclone * 0.6);
    const float regionalFront =
        evaluateCloudValueNoise3D((shearedDirection + 0.045 * warpOffset) * 24.0 + float3(7.3, 1.9, 5.1));
    return 0.62 * macroCyclone + 0.38 * regionalFront;
}

float evaluateCloudVerticalProfile(float heightFraction, float crownStrength) {
    // Crisp flat cumulus condensation base with smooth rounded dome crowns (zero horizon vertical slicing).
    const float crownTopFraction = lerp(0.58, 0.99, saturate(crownStrength));
    return smoothstep(0.0, 0.11, heightFraction) *
        (1.0 - smoothstep(crownTopFraction * 0.50, crownTopFraction, heightFraction));
}

// Inward dome height taper applied BEFORE coverage thresholding on close/mid cumulus (localStep < 600 m) so rising
// clouds taper organically into rounded domes instead of flat-topped cylinders, relaxing smoothly before grazing
// horizon rays (> 20 km) so far horizon decks keep zero vertical slicing and exact dual-span tangent continuity.
float evaluateCloudDomeFieldTaper(float heightFraction, float macroField, float cloudCoverage, float localStepMeters) {
    if (cloudCoverage >= 0.90 || localStepMeters >= 600.0) {
        return 1.0;
    }
    const float crownTopFraction = lerp(0.58, 1.0, saturate(macroField));
    const float domeRise = smoothstep(0.28, crownTopFraction, heightFraction);
    const float nearRangeWeight = 1.0 - smoothstep(260.0, 600.0, localStepMeters);
    const float taperStrength = lerp(0.15, 0.0, smoothstep(0.65, 0.90, cloudCoverage)) * nearRangeWeight;
    return 1.0 - taperStrength * (domeRise * domeRise);
}

// Isotropic high-frequency screen-space hash (Hoskins 2014; zero diagonal IGN striping) for volumetric step dithering.
float evaluateIsotropicCloudDither(float2 clipPositionPixels) {
    const float2 pixelCoordinate = floor(clipPositionPixels);
    float3 hashState = frac(
        float3(pixelCoordinate.x, pixelCoordinate.y, pixelCoordinate.x + pixelCoordinate.y * 0.5) *
        float3(0.1031, 0.1030, 0.0973)
    );
    hashState += dot(hashState, hashState.yzx + 33.33);
    return frac((hashState.x + hashState.y) * hashState.z);
}

// 4-octave Wrenninge (2013) multi-scattering cloud phase normalized strictly to 1 / (4*pi) per octave
// (spherical integral <= 1.0): octave 0 uses dual-lobe Henyey-Greenstein for bright silver/gold rims toward
// the Sun plus soft back-scatter; octaves 1..3 progressively broaden angular distribution.
float4 evaluateWrenningeCloudPhases(float cosineScatteringAngle, float forwardAsymmetry) {
    const float asymmetryOctave0 = clamp(forwardAsymmetry, 0.45, 0.84);
    const float asymmetryOctave1 = asymmetryOctave0 * 0.60;
    const float asymmetryOctave2 = asymmetryOctave0 * 0.36;
    const float asymmetryOctave3 = asymmetryOctave0 * 0.216;
    const float backAsymmetry = -0.26;
    const float backSquared = backAsymmetry * backAsymmetry;
    const float backLobe = (1.0 - backSquared) * atmosphericInverseFourPi /
        pow(max(1.0 + backSquared - 2.0 * backAsymmetry * cosineScatteringAngle, 1.0e-3), 1.5);
    const float forward0 = (1.0 - asymmetryOctave0 * asymmetryOctave0) * atmosphericInverseFourPi /
        pow(max(1.0 + asymmetryOctave0 * asymmetryOctave0 - 2.0 * asymmetryOctave0 * cosineScatteringAngle, 1.0e-3), 1.5);
    const float phase0 = min(lerp(backLobe, forward0, 0.78), 5.8 * atmosphericInverseFourPi);
    const float phase1 = min(
        (1.0 - asymmetryOctave1 * asymmetryOctave1) * atmosphericInverseFourPi /
            pow(max(1.0 + asymmetryOctave1 * asymmetryOctave1 - 2.0 * asymmetryOctave1 * cosineScatteringAngle, 1.0e-3), 1.5),
        3.6 * atmosphericInverseFourPi
    );
    const float phase2 = (1.0 - asymmetryOctave2 * asymmetryOctave2) * atmosphericInverseFourPi /
        pow(max(1.0 + asymmetryOctave2 * asymmetryOctave2 - 2.0 * asymmetryOctave2 * cosineScatteringAngle, 1.0e-3), 1.5);
    const float phase3 = (1.0 - asymmetryOctave3 * asymmetryOctave3) * atmosphericInverseFourPi /
        pow(max(1.0 + asymmetryOctave3 * asymmetryOctave3 - 2.0 * asymmetryOctave3 * cosineScatteringAngle, 1.0e-3), 1.5);
    return float4(phase0, phase1, phase2, phase3);
}

float evaluateVolumetricCloudShapeCharacter(float4 shapeSample, float cloudCoverage) {
    // Temperate skies favor billowy Perlin-Worley cauliflower domes blended with cellular cumulus banks; dense
    // overcast transitions smoothly toward closed stratiform decks (eliminating solar pinholes at 100% overcast).
    const float clampedCoverage = saturate(cloudCoverage);
    const float cumulusCharacter = 0.68 * shapeSample.r + 0.22 * shapeSample.b + 0.10 * shapeSample.g;
    const float stratiformCharacter = 0.55 * shapeSample.b + 0.45 * shapeSample.g;
    const float blendedCharacter = lerp(cumulusCharacter, stratiformCharacter, smoothstep(0.68, 0.98, clampedCoverage));
    return lerp(blendedCharacter, 0.72 + 0.28 * blendedCharacter, smoothstep(0.88, 1.0, clampedCoverage));
}

// Evaluates 3D volumetric cloud density from hardware-mipmapped tileable 64^3 Perlin-Worley shape (30 km repeat,
// macro-warped to break horizon tiling) and 64^3 Worley fractal cauliflower detail (3.2 km repeat) volumes with exact
// clear-sky early-out, dome-tapered cumulus crowns, step-Nyquist hardware LOD filtering, monotonic Schneider-Vos
// (2015) erosion, and exported detail billow state for directional 3D cauliflower surface self-shadowing.
float evaluateVolumetricCloudDensity3D(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume,
    float3 shearedPositionMeters, float3 shearedUpDirection, float macroField, float heightFraction,
    float cloudCoverage, float coverageThreshold, float pixelFootprintMeters, float localStepMeters,
    bool includeMicroDetail, out float shapeMipLevelOut, out float detailMipLevelOut,
    out float detailWeightOut, out float detailBillowOut
) {
    shapeMipLevelOut = 0.0;
    detailMipLevelOut = 0.0;
    detailWeightOut = 0.0;
    detailBillowOut = 0.5;
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }

    const float clampedCoverage = saturate(cloudCoverage);
    const float domeTaper = evaluateCloudDomeFieldTaper(heightFraction, macroField, clampedCoverage, localStepMeters);
    const float longitudinalFootprintMeters = max(pixelFootprintMeters, localStepMeters * 0.85);
    const float shapeWeight = 1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters);
    // Exact upper bound (shapeCharacter <= 1.0) skips 3D texture fetches across clear air.
    const float maximumPossibleField = lerp(macroField, 0.60 * macroField + 0.40, shapeWeight) * domeTaper;
    if (maximumPossibleField <= coverageThreshold) {
        return 0.0;
    }

    float combinedField = macroField;
    if (shapeWeight > 0.005) {
        // Gentle macro-streamline domain warp breaks up periodic tiling along the horizon at zero texture-fetch cost.
        const float3 macroWarpMeters = float3(macroField - 0.5, 0.0, 0.5 - macroField) * 5500.0;
        const float verticalStackScale = 0.16 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
        // Strictly monotonic step-Nyquist hardware LOD smooths 15..70 km grazing horizon decks (zero vertical slicing)
        // while capping cleanly at MIP 3.85 (4^3-8^3 lattice2 mesoscale bands) so 185+ km limb decks never wash out to
        // flat MIP 5-6 gray.
        const float shapeFootprintMeters = max(pixelFootprintMeters * 1.35, localStepMeters * 0.96);
        shapeMipLevelOut =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.40, 0.0, 3.85);
        const float3 shapeSampleCoordinates =
            (shearedPositionMeters + macroWarpMeters) * volumetricCloudShapeInverseRepeatPerMeter +
            shearedUpDirection * (heightFraction * verticalStackScale) + float3(0.08, 0.42, 0.16);
        const float4 shapeSample = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, shapeMipLevelOut);
        const float shapeCharacter = evaluateVolumetricCloudShapeCharacter(shapeSample, clampedCoverage);
        combinedField = lerp(macroField, 0.60 * macroField + 0.40 * shapeCharacter, shapeWeight);
    }

    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    float density = saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
    const float cumulusDetailAllowance = 1.0 - smoothstep(0.75, 0.95, clampedCoverage);
    if (includeMicroDetail && density > 0.0 && cumulusDetailAllowance > 0.01 && localStepMeters < 560.0) {
        // Crisp MIP 0-1 64^3 Worley cauliflower florets on overhead & close/mid cumulus (localStep < 560 m), tapering
        // cleanly before grazing horizon decks so far clouds stay silky-smooth and overcast steam skips detail fetches.
        detailWeightOut = cumulusDetailAllowance * (1.0 - smoothstep(200.0, 560.0, localStepMeters));
        const float detailFootprintMeters = max(pixelFootprintMeters * 2.0, localStepMeters * 0.28);
        detailMipLevelOut =
            clamp(log2(max(detailFootprintMeters / volumetricCloudDetailTexelMeters, 1.0)), 0.0, 6.0);
        const float3 detailSample = cloudDetailVolume.SampleLevel(
            shearedPositionMeters * volumetricCloudDetailInverseRepeatPerMeter, detailMipLevelOut
        ).rgb;
        // Bounded-derivative strictly monotonic Schneider-Vos cauliflower carving (zero halo rings).
        detailBillowOut = lerp(detailSample.r, 0.78 * detailSample.r + 0.22 * detailSample.b, 0.20);
        const float erosionStrength = lerp(0.66, 0.18, clampedCoverage) * detailWeightOut;
        const float heightErosionWeight = lerp(0.62, 1.0, heightFraction);
        const float erosion = (1.0 - detailBillowOut) * erosionStrength * heightErosionWeight;
        density = saturate(density - erosion * (0.45 + 0.55 * density));
    }
    return density;
}

// Fast 1-fetch L1-cached mipmapped 3D Perlin-Worley shadow density along the Sun/Moon light-march ray.
float evaluateVolumetricCloudShadowDensity3D(
    Sampler3D cloudShapeVolume, float3 shadowShearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float cloudCoverage, float coverageThreshold, float longitudinalFootprintMeters,
    float localStepMeters, float shadowMipLevel
) {
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }
    const float clampedCoverage = saturate(cloudCoverage);
    const float domeTaper = evaluateCloudDomeFieldTaper(heightFraction, macroField, clampedCoverage, localStepMeters);
    const float shapeWeight = 1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters);
    float combinedField = macroField;
    if (shapeWeight > 0.005) {
        const float3 macroWarpMeters = float3(macroField - 0.5, 0.0, 0.5 - macroField) * 5500.0;
        const float verticalStackScale = 0.16 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
        const float3 shapeSampleCoordinates =
            (shadowShearedPositionMeters + macroWarpMeters) * volumetricCloudShapeInverseRepeatPerMeter +
            shearedUpDirection * (heightFraction * verticalStackScale) + float3(0.08, 0.42, 0.16);
        const float4 shapeSample = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, min(shadowMipLevel, 6.0));
        const float shapeCharacter = evaluateVolumetricCloudShapeCharacter(shapeSample, clampedCoverage);
        combinedField = lerp(macroField, 0.60 * macroField + 0.40 * shapeCharacter, shapeWeight);
    }
    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    return saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
}

bool intersectConcentricSphereShell(
    float observerProjectionMeters, float impactDistanceSquared, float innerRadiusMeters, float outerRadiusMeters,
    out float firstEntryMeters, out float firstExitMeters, out float secondEntryMeters, out float secondExitMeters
) {
    firstEntryMeters = 0.0;
    firstExitMeters = 0.0;
    secondEntryMeters = 0.0;
    secondExitMeters = 0.0;
    const float outerDiscriminant = outerRadiusMeters * outerRadiusMeters - impactDistanceSquared;
    if (outerDiscriminant <= 0.0) {
        return false;
    }
    const float outerHalfChord = sqrt(outerDiscriminant);
    const float innerDiscriminant = innerRadiusMeters * innerRadiusMeters - impactDistanceSquared;
    const float observerRadiusSquared = impactDistanceSquared + observerProjectionMeters * observerProjectionMeters;
    const float innerRadiusSquared = innerRadiusMeters * innerRadiusMeters;
    const float outerRadiusSquared = outerRadiusMeters * outerRadiusMeters;

    if (observerRadiusSquared < innerRadiusSquared) {
        if (innerDiscriminant <= 0.0) {
            return false;
        }
        firstEntryMeters = max(observerProjectionMeters, sqrt(innerDiscriminant));
        firstExitMeters = outerHalfChord;
    } else if (observerRadiusSquared <= outerRadiusSquared) {
        firstEntryMeters = observerProjectionMeters;
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    } else {
        firstEntryMeters = max(observerProjectionMeters, -outerHalfChord);
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    }
    if (firstExitMeters <= firstEntryMeters && secondExitMeters > secondEntryMeters) {
        firstEntryMeters = secondEntryMeters;
        firstExitMeters = secondExitMeters;
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }
    return firstExitMeters > firstEntryMeters;
}

// Pre-samples the 265-980 km macro weather field, Coriolis shear rotation, and 2-point solar transmittance for one
// continuous ray span [spanEntryRayMeters, spanExitRayMeters] in a compact register-friendly payload.
ActiveCloudSpanState buildActiveCloudSpanState(
    float3 closestPointMeters, float3 viewDirectionUnit, float spanEntryRayMeters, float spanExitRayMeters,
    float planetRadiusMeters, float rayCoverageThreshold, float solarGain, float3 sunDirectionUnit,
    float solarAngularRadiusRadians, float atmosphereRadiusMeters, float safeScaleHeightMeters,
    float inverseScaleHeight, float mieScaleHeightRatio, float inverseMieScaleHeight,
    float3 physicalRayleigh, float3 physicalMieAndAbsorption,
    float groundFogExtinctionPerMeter, float groundFogScaleHeightMeters
) {
    ActiveCloudSpanState spanState;
    spanState.startSunlight = float3(0.0, 0.0, 0.0);
    spanState.endSunlight = float3(0.0, 0.0, 0.0);

    const float spanMidpointRayMeters = 0.5 * (spanEntryRayMeters + spanExitRayMeters);
    const float3 startPosition = closestPointMeters + viewDirectionUnit * spanEntryRayMeters;
    const float3 midpointPosition = closestPointMeters + viewDirectionUnit * spanMidpointRayMeters;
    const float3 endPosition = closestPointMeters + viewDirectionUnit * spanExitRayMeters;

    const float startRadiusSquared = dot(startPosition, startPosition);
    const float startRadiusMeters = sqrt(startRadiusSquared);
    const float midpointRadiusMeters = length(midpointPosition);
    const float endRadiusSquared = dot(endPosition, endPosition);
    const float endRadiusMeters = sqrt(endRadiusSquared);

    const float3 startUnitDirection = startPosition / max(startRadiusMeters, 1.0);
    const float3 midpointUnitDirection = midpointPosition / max(midpointRadiusMeters, 1.0);
    const float3 endUnitDirection = endPosition / max(endRadiusMeters, 1.0);
    const float startShearAngle = 0.16 * sin(startUnitDirection.y * 5.2);
    const float endShearAngle = 0.16 * sin(endUnitDirection.y * 5.2);
    spanState.startShearRotation = float2(cos(startShearAngle), sin(startShearAngle));
    spanState.endShearRotation = float2(cos(endShearAngle), sin(endShearAngle));
    const float2 midpointShearRotation = normalize(spanState.startShearRotation + spanState.endShearRotation);
    spanState.macroStart = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(startUnitDirection, spanState.startShearRotation.x, spanState.startShearRotation.y)
    );
    spanState.macroMidpoint = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(midpointUnitDirection, midpointShearRotation.x, midpointShearRotation.y)
    );
    spanState.macroEnd = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(endUnitDirection, spanState.endShearRotation.x, spanState.endShearRotation.y)
    );
    const float maximumMacroField = max(max(spanState.macroStart, spanState.macroMidpoint), spanState.macroEnd);
    // Exact upper bound (shapeCharacter <= 1.0 -> max combinedField <= 0.60 * macro + 0.40).
    spanState.hasPossibleClouds = (0.60 * maximumMacroField + 0.40 > rayCoverageThreshold);

    if (spanState.hasPossibleClouds && solarGain > 0.0) {
        const float startAltitudeMeters = max(0.0, startRadiusMeters - planetRadiusMeters);
        const float endAltitudeMeters = max(0.0, endRadiusMeters - planetRadiusMeters);
        spanState.startSunlight = solarGain * atmosphericShellSunTransmittance(
            startPosition, startRadiusSquared, exp(-startAltitudeMeters * inverseScaleHeight),
            exp(-startAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption, true, groundFogExtinctionPerMeter, groundFogScaleHeightMeters
        );
        spanState.endSunlight = solarGain * atmosphericShellSunTransmittance(
            endPosition, endRadiusSquared, exp(-endAltitudeMeters * inverseScaleHeight),
            exp(-endAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption, true, groundFogExtinctionPerMeter, groundFogScaleHeightMeters
        );
    }
    return spanState;
}

// 24-step geometrically-spaced mipmapped 3D Perlin-Worley sky volumetric cloud raymarch with step-adaptive Hoskins
// (2014) isotropic hash dither, strictly monotonic step-Nyquist hardware LOD filtering, 2-tap L1-cached macro Sun
// light-march + 1-tap directional cauliflower detail relief, 4-octave Wrenninge (2013) multi-scattering phase,
// Schneider-Vos (2015) Beer-Powder, 2-tap Moon-lit night clouds, sky-dome fill, and magma-ocean belly underglow.
VolumetricCloudSample evaluateVolumetricCloudDeck3D(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 moonDirectionUnit, float lunarIrradianceScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false
) {
    VolumetricCloudSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.transmittance = 1.0;
    result.meanHitDistanceMeters = -1.0;
    result.hitCloudDeck = false;

    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudCoverageFade = smoothstep(0.0, 0.05, cloudCoverage);
    const float peakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) * cloudCoverageFade;
    if (cloudCoverage <= 1.0e-4 || cloudThicknessMeters <= 1.0 || peakExtinctionPerMeter <= 1.0e-8) {
        return result;
    }

    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
    const float observerRadiusMeters = length(observerPositionMeters);
    const float effectiveOccluderRadiusMeters =
        min(planetRadiusMeters, max(observerRadiusMeters - 10000.0, 1.0));
    const float planetDiscriminant =
        effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - impactDistanceSquared;
    const float innerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    const float outerRadiusMeters = innerRadiusMeters + cloudThicknessMeters;

    float entryMeters = 0.0;
    float exitMeters = 0.0;
    float secondEntryMeters = 0.0;
    float secondExitMeters = 0.0;
    if (!intersectConcentricSphereShell(
            observerProjectionMeters, impactDistanceSquared, innerRadiusMeters, outerRadiusMeters,
            entryMeters, exitMeters, secondEntryMeters, secondExitMeters)) {
        return result;
    }
    if (observerProjectionMeters < 0.0 && planetDiscriminant > 0.0) {
        exitMeters = min(exitMeters, -sqrt(planetDiscriminant));
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }
    // Extend cloud reach past the limb-to-cloud-base tangent distance (~224-385 km at 0.5-3 km altitude) and match
    // sampleHorizonFade's exact 460 km zero cutoff so invisible far fragments never spawn spurious second spans.
    const float maximumCloudDistanceMeters = 460000.0;
    const float maximumRayMeters = observerProjectionMeters + maximumCloudDistanceMeters;
    float clampedExitMeters = min(exitMeters, maximumRayMeters);
    if (clampedExitMeters <= entryMeters) {
        return result;
    }
    float clampedSecondEntryMeters = max(secondEntryMeters, clampedExitMeters);
    float clampedSecondExitMeters = min(secondExitMeters, maximumRayMeters);
    // Split any single U-shaped span straddling closest approach (s = 0) into contiguous descent [entry, 0] and
    // ascent [0, clampedExit] spans so sunlight, macro weather, shear rotation, and ambient reference stay strictly
    // C0-continuous across the inner cloud-base tangent (d = R_inner) and sample true low-altitude twilight light.
    if (clampedSecondExitMeters <= clampedSecondEntryMeters && entryMeters < 0.0 && clampedExitMeters > 0.0) {
        clampedSecondEntryMeters = 0.0;
        clampedSecondExitMeters = clampedExitMeters;
        clampedExitMeters = 0.0;
    }
    const float firstSpanMeters = clampedExitMeters - entryMeters;
    const float secondSpanMeters = max(0.0, clampedSecondExitMeters - clampedSecondEntryMeters);
    const float totalMarchLengthMeters = firstSpanMeters + secondSpanMeters;
    const bool hasSecondSpan = (secondSpanMeters > 0.0);

    const float entryDistanceFromObserver = max(0.0, entryMeters - observerProjectionMeters);
    if (entryDistanceFromObserver >= maximumCloudDistanceMeters) {
        return result;
    }

    // Geometrically-spaced 24-step march packs fine steps into the 2-35 km cumulus dome zone while preserving fine
    // enough vertical sampling across 20-70 km horizon decks (C-infinity across all four concentric shell boundaries).
    static const int stepCount = 24;
    const float stretchRate = clamp(totalMarchLengthMeters / 28000.0, 0.01, 2.4);
    const float inverseExponentialSpan = 1.0 / (exp(stretchRate) - 1.0);
    const float stepRatio = exp(stretchRate / float(stepCount));
    const float ditherFraction = evaluateIsotropicCloudDither(clipPositionPixels);

    // Evaluate atmospheric optical parameters and span-length-weighted ambient reference (strictly C0-continuous
    // across all four concentric shell boundaries; identical to Span 1 midpoint on single-span sky rays).
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption =
        physicalMie + max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float inverseMieScaleHeight = inverseScaleHeight / mieScaleHeightRatio;
    const float groundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    const float groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
    const float rayCoverageThreshold = evaluateCloudCoverageThreshold(cloudCoverage);

    const float firstSpanMidpointRayMeters = 0.5 * (entryMeters + clampedExitMeters);
    const float3 firstSpanMidpointPosition = closestPointMeters + viewDirectionUnit * firstSpanMidpointRayMeters;
    float midpointRadiusMeters = length(firstSpanMidpointPosition);
    float3 midpointPosition = firstSpanMidpointPosition;
    float midpointDistanceFromObserver = max(0.0, firstSpanMidpointRayMeters - observerProjectionMeters);
    if (hasSecondSpan) {
        const float secondSpanWeight = secondSpanMeters / max(totalMarchLengthMeters, 1.0e-3);
        const float secondSpanMidpointRayMeters = 0.5 * (clampedSecondEntryMeters + clampedSecondExitMeters);
        const float3 secondSpanMidpointPosition = closestPointMeters + viewDirectionUnit * secondSpanMidpointRayMeters;
        const float secondSpanMidpointRadiusMeters = length(secondSpanMidpointPosition);
        const float3 firstMidpointUnit = firstSpanMidpointPosition / max(midpointRadiusMeters, 1.0);
        const float3 secondMidpointUnit = secondSpanMidpointPosition / max(secondSpanMidpointRadiusMeters, 1.0);
        midpointRadiusMeters = lerp(midpointRadiusMeters, secondSpanMidpointRadiusMeters, secondSpanWeight);
        midpointPosition = normalize(lerp(firstMidpointUnit, secondMidpointUnit, secondSpanWeight)) * midpointRadiusMeters;
        midpointDistanceFromObserver = max(
            0.0, lerp(firstSpanMidpointRayMeters, secondSpanMidpointRayMeters, secondSpanWeight) - observerProjectionMeters
        );
    }

    float lunarSolarVisibility = 1.0;
    if (enableLunarEclipse && solarLuminosityScale > 0.0) {
        const float3 midpointInRadii = midpointPosition / max(planetRadiusMeters, 1.0);
        lunarSolarVisibility = evaluateVisibleSolarDiscFraction(
            eclipseGeometry.sunCenterAndRadius.xyz - midpointInRadii,
            eclipseGeometry.sunCenterAndRadius.w,
            eclipseGeometry.moonCenterAndRadius.xyz - midpointInRadii,
            eclipseGeometry.moonCenterAndRadius.w
        );
    }
    const float solarGain = solarLuminosityScale * lunarSolarVisibility;

    // Hold ONLY one active span payload across the 24-step loop to preserve full Metal SIMD occupancy (zero extra
    // live registers on single-span rays; dual-span rays reload Span 2 in place upon crossing firstSpanMeters).
    ActiveCloudSpanState activeSpan = buildActiveCloudSpanState(
        closestPointMeters, viewDirectionUnit, entryMeters, clampedExitMeters, planetRadiusMeters,
        rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians, atmosphereRadiusMeters,
        safeScaleHeightMeters, inverseScaleHeight, mieScaleHeightRatio, inverseMieScaleHeight, physicalRayleigh,
        physicalMieAndAbsorption, groundFogExtinctionPerMeter, groundFogScaleHeightMeters
    );
    if (!hasSecondSpan && !activeSpan.hasPossibleClouds) {
        return result;
    }

    const float3 midpointUnitDirection = midpointPosition / max(midpointRadiusMeters, 1.0);
    const float midpointSolarZenith = dot(midpointUnitDirection, sunDirectionUnit);
    const float midpointAltitudeMeters = max(0.0, midpointRadiusMeters - planetRadiusMeters);
    const float midpointRayleighDensity = exp(-midpointAltitudeMeters * inverseScaleHeight);
    const float midpointMieDensity = exp(-midpointAltitudeMeters * inverseMieScaleHeight);
    const float midpointFogDensity = exp(-midpointAltitudeMeters / groundFogScaleHeightMeters);
    const float3 cloudTransportAbove =
        physicalRayleigh * midpointRayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * midpointMieDensity) +
        float3(groundFogVerticalOpticalDepth * ((1.0 - mieAsymmetry) * midpointFogDensity));
    const float3 cloudTopDownPenetration =
        evaluateAtmosphericTopDownPenetration(cloudTransportAbove, multiScatterWeight, max(midpointSolarZenith, 0.0));

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(optics.cloudAlbedoAndPhaseAsymmetry.w, 0.45, 0.84);
    const float4 sunWrenningePhases = evaluateWrenningeCloudPhases(cosineScatteringAngle, forwardAsymmetry);
    const float powderStrength = lerp(0.76, 0.54, smoothstep(-0.30, 0.50, cosineScatteringAngle));

    const float lowSunUndersideFactor = 1.0 - smoothstep(0.0, 0.20, midpointSolarZenith);
    const float diffuseSolarVisibility = smoothstep(-0.14, 0.24, midpointSolarZenith) * lunarSolarVisibility;

    const float moonDirectionLength = length(moonDirectionUnit);
    const float3 normalizedMoonDirection =
        moonDirectionLength > 1.0e-5 ? (moonDirectionUnit / moonDirectionLength) : float3(0.0, 1.0, 0.0);
    const float midpointMoonZenith = dot(midpointUnitDirection, normalizedMoonDirection);
    const float moonHorizonVisibility = smoothstep(-0.04, 0.08, midpointMoonZenith);
    const float effectiveLunarGain =
        (moonDirectionLength > 1.0e-5 && lunarIrradianceScale > 1.0e-4)
            ? (lunarIrradianceScale * moonHorizonVisibility * (1.0 - smoothstep(-0.02, 0.10, midpointSolarZenith)))
            : 0.0;
    const bool enableMoonlitClouds = effectiveLunarGain > 1.0e-4;
    const float4 moonWrenningePhases = enableMoonlitClouds
        ? evaluateWrenningeCloudPhases(clamp(dot(viewDirectionUnit, normalizedMoonDirection), -1.0, 1.0), forwardAsymmetry)
        : float4(0.0, 0.0, 0.0, 0.0);
    const float3 directLunarCloudTint = float3(0.84, 0.90, 1.00);

    // Keep thin-atmosphere cloud bellies cool twilight Rayleigh blue so fiery sunset rims pop in true warm/cool
    // contrast; warm dense >20 bar overcast clouds continuously to match the amber-brown Chandrasekhar sky.
    const float3 cloudTwilightWarmth = lerp(
        lerp(float3(0.76, 0.88, 1.12), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.16, midpointSolarZenith)),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, midpointSolarZenith)),
        multiScatterWeight
    );
    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 skyAmbientTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseFirstSpanMeters = 1.0 / max(firstSpanMeters, 1.0e-3);
    const float inverseSecondSpanMeters = 1.0 / max(secondSpanMeters, 1.0e-3);

    float transmittance = 1.0;
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;

    float exponentialEdge = 1.0;
    float offsetStartMeters = 0.0;
    bool loadedSecondSpan = false;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        exponentialEdge *= stepRatio;
        const float offsetEndMeters = (stepIndex == stepCount - 1)
            ? totalMarchLengthMeters
            : (totalMarchLengthMeters * (exponentialEdge - 1.0) * inverseExponentialSpan);
        const float localStepMeters = max(0.0, offsetEndMeters - offsetStartMeters);
        const float midpointOffsetStepMeters = offsetStartMeters + 0.5 * localStepMeters;
        const float midpointStepRayMeters = midpointOffsetStepMeters <= firstSpanMeters
            ? (entryMeters + midpointOffsetStepMeters)
            : (clampedSecondEntryMeters + (midpointOffsetStepMeters - firstSpanMeters));
        const float approximateDistanceMeters = max(1.0, midpointStepRayMeters - observerProjectionMeters);
        // Step-adaptive isotropic dither: gentle (0.24) on fine overhead steps (silky native non-TAA cloud edges with
        // zero sand stipple), full (1.0) on mid-horizon grazing steps (zero wood-grain slicing), and damped to 0
        // beyond 85..185 km for razor-clean far limbs.
        const float nearStepDither = lerp(0.24, 1.0, smoothstep(200.0, 500.0, localStepMeters));
        const float ditherAmplitude = nearStepDither * (1.0 - smoothstep(85000.0, 185000.0, approximateDistanceMeters));
        const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);
        const float marchOffsetMeters = offsetStartMeters + localDitherFraction * localStepMeters;
        offsetStartMeters = offsetEndMeters;
        if (localStepMeters <= 1.0e-3) {
            continue;
        }
        const bool inSecondSpan = hasSecondSpan && (marchOffsetMeters > firstSpanMeters);
        if (inSecondSpan && !loadedSecondSpan) {
            loadedSecondSpan = true;
            activeSpan = buildActiveCloudSpanState(
                closestPointMeters, viewDirectionUnit, clampedSecondEntryMeters, clampedSecondExitMeters,
                planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
                atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, mieScaleHeightRatio,
                inverseMieScaleHeight, physicalRayleigh, physicalMieAndAbsorption, groundFogExtinctionPerMeter,
                groundFogScaleHeightMeters
            );
            if (!activeSpan.hasPossibleClouds) {
                break;
            }
        }
        if (!activeSpan.hasPossibleClouds) {
            continue;
        }
        const float sampleRayMeters = inSecondSpan
            ? (clampedSecondEntryMeters + (marchOffsetMeters - firstSpanMeters))
            : (entryMeters + marchOffsetMeters);
        const float distanceFromObserver = max(1.0, sampleRayMeters - observerProjectionMeters);
        const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, distanceFromObserver);
        if (sampleHorizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float3 sampleUpDirection = samplePosition / max(sampleRadiusMeters, 1.0);
        const float heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float pixelFootprintMeters = distanceFromObserver * 0.0012;
        const float spanFraction = inSecondSpan
            ? saturate((marchOffsetMeters - firstSpanMeters) * inverseSecondSpanMeters)
            : saturate(marchOffsetMeters * inverseFirstSpanMeters);
        const float2 interpolatedShearRotation =
            normalize(lerp(activeSpan.startShearRotation, activeSpan.endShearRotation, spanFraction));
        const float cosineShear = interpolatedShearRotation.x;
        const float sineShear = interpolatedShearRotation.y;
        const float3 sampleShearedPosition =
            rotateDirectionAroundSpinAxis(samplePosition, cosineShear, sineShear);
        const float3 sampleShearedUpDirection =
            rotateDirectionAroundSpinAxis(sampleUpDirection, cosineShear, sineShear);
        const float sampleMacroField = spanFraction < 0.5
            ? lerp(activeSpan.macroStart, activeSpan.macroMidpoint, spanFraction * 2.0)
            : lerp(activeSpan.macroMidpoint, activeSpan.macroEnd, (spanFraction - 0.5) * 2.0);

        float shapeMipLevel = 0.0;
        float detailMipLevel = 0.0;
        float detailWeight = 0.0;
        float detailBillow = 0.5;
        const float localDensity = evaluateVolumetricCloudDensity3D(
            cloudShapeVolume, cloudDetailVolume, sampleShearedPosition, sampleShearedUpDirection, sampleMacroField,
            heightFraction, cloudCoverage, rayCoverageThreshold, pixelFootprintMeters, localStepMeters,
            transmittance >= 0.015, shapeMipLevel, detailMipLevel, detailWeight, detailBillow
        );
        if (localDensity <= 0.002) {
            continue;
        }

        const float segmentOpticalDepth = localDensity * peakExtinctionPerMeter * localStepMeters * sampleHorizonFade;
        const float segmentTransmittance = exp(-segmentOpticalDepth);
        // Once transmittance drops below 0.004, further in-scattered radiance is strictly sub-LSB (< 0.4% weight);
        // skip the light-march & lighting work while continuing exact Beer-Lambert extinction down to 1e-7 so opaque
        // storm clouds fully block the daytime Solar disc and nighttime 1st-magnitude stars.
        if (transmittance >= 0.004) {
            const float segmentWeight = transmittance * (1.0 - segmentTransmittance);
            const float3 stepDirectSunlight = lerp(activeSpan.startSunlight, activeSpan.endSunlight, spanFraction);
            const float stepSunEnergy = max(stepDirectSunlight.x, max(stepDirectSunlight.y, stepDirectSunlight.z));
            const float undersideShadowRelief =
                lerp(1.0, lerp(0.45, 1.0, smoothstep(0.0, 0.35, heightFraction)), lowSunUndersideFactor);

            float3 directCloudScattering = float3(0.0, 0.0, 0.0);
            if (stepSunEnergy > 1.0e-5) {
                // Branchless 2-tap L1-cached macro Sun light-march + 1-tap directional cauliflower detail relief
                // carves 3D sunlit florets and shaded crevices across the entire cloud face and underside.
                const float sunHeightSlope = dot(sampleUpDirection, sunDirectionUnit) * inverseThickness;
                const float3 shearedSunDirection =
                    rotateDirectionAroundSpinAxis(sunDirectionUnit, cosineShear, sineShear);
                const float baseShadowMipLevel = shapeMipLevel + 0.9;
                float shadowOpticalDepth = localDensity * (0.14 * cloudThicknessMeters);
                float shadowReachMeters = 0.24 * cloudThicknessMeters;
                float shadowTraveledMeters = 0.0;
                [unroll]
                for (int shadowTapIndex = 0; shadowTapIndex < 2; ++shadowTapIndex) {
                    const float tapDistanceMeters = shadowTraveledMeters + shadowReachMeters * 0.72;
                    const float shadowHeight = saturate(heightFraction + sunHeightSlope * tapDistanceMeters);
                    const float shadowDensity = evaluateVolumetricCloudShadowDensity3D(
                        cloudShapeVolume, sampleShearedPosition + shearedSunDirection * tapDistanceMeters,
                        sampleShearedUpDirection, sampleMacroField, shadowHeight, cloudCoverage, rayCoverageThreshold,
                        max(pixelFootprintMeters * (shadowTapIndex == 0 ? 2.0 : 3.8), localStepMeters * 0.85),
                        localStepMeters, baseShadowMipLevel + float(shadowTapIndex) * 0.95
                    );
                    shadowOpticalDepth += shadowDensity * shadowReachMeters;
                    shadowTraveledMeters += shadowReachMeters;
                    shadowReachMeters *= 3.0;
                }
                float detailReliefGain = 1.0;
                if (detailWeight > 0.05 && transmittance > 0.08) {
                    // 1-tap L1-cached sunward Worley floret probe on the visible outer skin of cumulus clouds (C0-smooth
                    // transmittance fade over [0.08, 0.24] prevents iso-transmittance contour steps): florets facing the
                    // Sun catch crisp white/gold highlights while shadowed sides fall into 3D crevices.
                    const float detailReliefWeight = detailWeight * smoothstep(0.08, 0.24, transmittance);
                    const float sunwardDetailBillow = cloudDetailVolume.SampleLevel(
                        (sampleShearedPosition + shearedSunDirection * 240.0) *
                            volumetricCloudDetailInverseRepeatPerMeter,
                        min(detailMipLevel + 0.25, 6.0)
                    ).r;
                    const float floretFacingSun = detailBillow - sunwardDetailBillow;
                    shadowOpticalDepth += max(0.0, sunwardDetailBillow - 0.32) *
                        (detailReliefWeight * 0.36 * cloudThicknessMeters * localDensity);
                    detailReliefGain = clamp(1.0 + floretFacingSun * (0.82 * detailReliefWeight), 0.58, 1.42);
                }
                shadowOpticalDepth *= peakExtinctionPerMeter * undersideShadowRelief;
                const float characteristicOpticalDepth =
                    localDensity * peakExtinctionPerMeter * (0.12 * cloudThicknessMeters) + 0.45 * shadowOpticalDepth;
                const float powderFactor = 1.0 - powderStrength * exp(-2.2 * characteristicOpticalDepth);
                const float4 octaveTransmittance = exp(-shadowOpticalDepth * float4(1.0, 0.46, 0.21, 0.08));
                // Strictly unit-sum Wrenninge octave weights (spherical mean of combined phase <= 1 / (4*pi))
                // paired with physical solar irradiance E_sun = 1.15 * pi plus conservative bounded internal
                // diffuse multi-scattering (<= 0.50 * E_sun / pi, keeping sunlit tops strictly <= 1.15 white furnace).
                const float4 octaveWeights = float4(0.535 * powderFactor, 0.267, 0.134, 0.064);
                const float wrenningeScatter =
                    detailReliefGain * dot(octaveTransmittance * octaveWeights, sunWrenningePhases);
                const float internalDiffuseMultiScatter =
                    0.50 * (0.5 * (octaveTransmittance.z + octaveTransmittance.w)) *
                    powderFactor * (0.30 + 0.70 * heightFraction);
                directCloudScattering += stepDirectSunlight *
                    (referenceSolarIrradianceScale * wrenningeScatter +
                     referenceSolarIrradianceOverPi * internalDiffuseMultiScatter);
            }

            if (enableMoonlitClouds && stepSunEnergy < 0.08) {
                const float moonHeightSlope = dot(sampleUpDirection, normalizedMoonDirection) * inverseThickness;
                const float3 shearedMoonDirection =
                    rotateDirectionAroundSpinAxis(normalizedMoonDirection, cosineShear, sineShear);
                float moonShadowOpticalDepth = localDensity * (0.12 * cloudThicknessMeters);
                float moonReachMeters = 0.22 * cloudThicknessMeters;
                float moonTraveledMeters = 0.0;
                const float baseMoonMipLevel = shapeMipLevel + 1.2;
                [unroll]
                for (int moonTapIndex = 0; moonTapIndex < 2; ++moonTapIndex) {
                    const float tapDistanceMeters = moonTraveledMeters + moonReachMeters * 0.72;
                    const float moonShadowHeight = saturate(heightFraction + moonHeightSlope * tapDistanceMeters);
                    const float moonShadowDensity = evaluateVolumetricCloudShadowDensity3D(
                        cloudShapeVolume, sampleShearedPosition + shearedMoonDirection * tapDistanceMeters,
                        sampleShearedUpDirection, sampleMacroField, moonShadowHeight, cloudCoverage,
                        rayCoverageThreshold, max(pixelFootprintMeters * 2.5, localStepMeters * 0.85),
                        localStepMeters, baseMoonMipLevel + float(moonTapIndex) * 0.90
                    );
                    moonShadowOpticalDepth += moonShadowDensity * moonReachMeters;
                    moonTraveledMeters += moonReachMeters;
                    moonReachMeters *= 2.6;
                }
                moonShadowOpticalDepth *= peakExtinctionPerMeter * 1.35;
                const float4 moonOctaveTransmittance = exp(-moonShadowOpticalDepth * float4(1.0, 0.44, 0.19, 0.07));
                const float4 moonOctaveWeights = float4(0.50, 0.28, 0.15, 0.07);
                const float twilightHandOff = 1.0 - smoothstep(0.01, 0.08, stepSunEnergy);
                const float moonAmbientFill = 0.24 + 0.32 * heightFraction;
                directCloudScattering += directLunarCloudTint *
                    (effectiveLunarGain * twilightHandOff *
                     (atmosphericPi * dot(moonOctaveTransmittance * moonOctaveWeights, moonWrenningePhases) +
                      moonAmbientFill));
            }

            const float heightAmbientFactor = 0.045 + 0.14 * pow(heightFraction, 0.92);
            float3 localScattering = directCloudScattering +
                (skyAmbientTint * cloudTopDownPenetration * cloudTwilightWarmth) *
                    (heightAmbientFactor * diffuseSolarVisibility * referenceSolarIrradianceOverPi * solarLuminosityScale);
            if (hasThermalUnderglow) {
                localScattering +=
                    lowerThermalRadiance * (0.42 * (1.0 - 0.65 * heightFraction) * exp(-1.2 * heightFraction));
            }

            accumulatedRadiance += segmentWeight * (cloudAlbedo * localScattering);
            weightedDistanceSum += segmentWeight * distanceFromObserver;
            weightSum += segmentWeight;
        }
        transmittance *= segmentTransmittance;
        if (transmittance < 1.0e-7) {
            break;
        }
    }

    result.radiance = accumulatedRadiance;
    result.transmittance = transmittance;
    result.hitCloudDeck = (weightSum > 1.0e-4);
    result.meanHitDistanceMeters = result.hitCloudDeck
        ? (weightedDistanceSum / weightSum)
        : midpointDistanceFromObserver;
    return result;
}

// Parallax surface cloud shadow factor [0.30, 1.0] for the 3D orbital globe and planet surface (strictly 1.0 when
// clouds are absent or when surfaceAltitudeMeters lies above the cloud deck top).
float evaluateOrbitalGlobeCloudShadow(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters, AtmosphericOpticalUniforms optics,
    float surfaceAltitudeMeters = 0.0
) {
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4) {
        return 1.0;
    }
    const float sunCosine = dot(surfaceNormalUnit, sunDirectionUnit);
    if (sunCosine <= 0.0) {
        return 1.0;
    }
    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudTopAltitudeMeters = cloudBaseAltitudeMeters + cloudThicknessMeters;
    const float aboveBaseWeight =
        saturate((cloudTopAltitudeMeters - surfaceAltitudeMeters) / max(cloudThicknessMeters, 1.0));
    if (aboveBaseWeight <= 1.0e-4) {
        return 1.0;
    }
    const float cloudMidpointAltitudeMeters = cloudBaseAltitudeMeters + 0.5 * cloudThicknessMeters;
    const float heightToCloudMidpointMeters = max(0.0, cloudMidpointAltitudeMeters - surfaceAltitudeMeters);
    const float shadowDistanceMeters =
        min(heightToCloudMidpointMeters / max(sunCosine, 0.15), 8.0 * heightToCloudMidpointMeters);
    const float surfaceRadiusMeters = max(planetRadiusMeters + surfaceAltitudeMeters, 1.0);
    const float3 cloudHitDirection =
        normalize(surfaceNormalUnit * surfaceRadiusMeters + sunDirectionUnit * shadowDistanceMeters);
    const float macroField = sampleCloudMacroField(applyCloudCoriolisShear(cloudHitDirection));
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
    const float shadowDensity =
        saturate((macroField - threshold) / max(1.0 - threshold, 0.12)) * smoothstep(0.0, 0.05, cloudCoverage) *
        aboveBaseWeight;
    return lerp(1.0, 0.30, shadowDensity * smoothstep(0.0, 0.20, sunCosine));
}

// Evaluates analytic planetary cloud-deck shadow attenuation for chart-space surface and dynamic-voxel fragments,
// transforming chart axes to planetary world directions so shadows match sky volumetric clouds and orbital globe views.
float evaluateSurfaceChartCloudShadow(
    float3 chartRadialUpUnit, float3 chartSunDirectionUnit, float3 chartEastWorld, float3 chartUpWorld,
    float3 chartSouthWorld, float planetRadiusMeters, float surfaceAltitudeMeters,
    AtmosphericOpticalUniforms optics
) {
    if (optics.cloudDeckAltitudeCoverageAndExtinction.z <= 1.0e-4) {
        return 1.0;
    }
    const float3 worldSurfaceNormalRaw =
        chartEastWorld * chartRadialUpUnit.x +
        chartUpWorld * chartRadialUpUnit.y +
        chartSouthWorld * chartRadialUpUnit.z;
    const float3 worldSunDirectionRaw =
        chartEastWorld * chartSunDirectionUnit.x +
        chartUpWorld * chartSunDirectionUnit.y +
        chartSouthWorld * chartSunDirectionUnit.z;
    const float3 worldSurfaceNormal =
        dot(worldSurfaceNormalRaw, worldSurfaceNormalRaw) > 1.0e-6 ? normalize(worldSurfaceNormalRaw) : chartRadialUpUnit;
    const float3 worldSunDirection =
        dot(worldSunDirectionRaw, worldSunDirectionRaw) > 1.0e-6 ? normalize(worldSunDirectionRaw) : chartSunDirectionUnit;
    return evaluateOrbitalGlobeCloudShadow(
        worldSurfaceNormal, worldSunDirection, planetRadiusMeters, optics, surfaceAltitudeMeters
    );
}

// Fast 3-octave planetary cloud deck with 1-tap sun bump relief & magma underglow for the 3D orbital globe.
OrbitalCloudDeckSample evaluateOrbitalGlobeCloudDeck(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float solarLuminosityScale, float eclipseVisibility,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics
) {
    OrbitalCloudDeckSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.opacity = 0.0;

    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudCoverageFade = smoothstep(0.0, 0.05, cloudCoverage);
    if (cloudCoverage <= 1.0e-4 || cloudCoverageFade <= 1.0e-5) {
        return result;
    }
    const float3 sheared = applyCloudCoriolisShear(surfaceNormalUnit);
    const float macroField = sampleCloudMacroField(sheared);
    const float orbitalDetail = evaluateCloudValueNoise3D(sheared * 92.0 + float3(4.1, 2.7, 8.9));
    const float combinedField = 0.78 * macroField + 0.22 * orbitalDetail;
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
    const float rawDensity = saturate((combinedField - threshold) / max(1.0 - threshold, 0.12));
    if (rawDensity <= 0.005) {
        return result;
    }

    const float opacity = saturate(pow(rawDensity, 0.72) * lerp(0.68, 0.94, cloudCoverage) * cloudCoverageFade);
    const float sunZenith = dot(surfaceNormalUnit, sunDirectionUnit);
    const float horizonMask = smoothstep(-0.08, 0.10, sunZenith);
    // 1-tap sun-direction bump/self-shadow relief gives cloud tops crisp three-dimensional embossing near terminator.
    const float3 bumpedDirection = normalize(surfaceNormalUnit + sunDirectionUnit * 0.0045);
    const float bumpedField = sampleCloudMacroField(applyCloudCoriolisShear(bumpedDirection));
    const float bumpRelief = clamp(1.0 + 1.6 * (macroField - bumpedField), 0.55, 1.30);

    const float cloudAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.5 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudRadiusMeters = planetRadiusMeters + cloudAltitudeMeters;
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float groundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    const float groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
    const float cloudRayleighDensity = exp(-cloudAltitudeMeters / safeScaleHeightMeters);
    const float cloudMieDensity = exp(-cloudAltitudeMeters / (safeScaleHeightMeters * mieScaleHeightRatio));
    const float cloudFogDensity = exp(-cloudAltitudeMeters / groundFogScaleHeightMeters);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption =
        physicalMie + max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 sunTransmittance = (horizonMask > 0.0 && solarLuminosityScale > 0.0)
        ? atmosphericShellSunTransmittance(
              surfaceNormalUnit * cloudRadiusMeters, cloudRadiusMeters * cloudRadiusMeters, cloudRayleighDensity,
              cloudMieDensity, sunDirectionUnit, solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters,
              safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh, physicalMieAndAbsorption, true,
              groundFogExtinctionPerMeter, groundFogScaleHeightMeters)
        : float3(0.0, 0.0, 0.0);

    const float3 cloudTransportAbove =
        physicalRayleigh * cloudRayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * cloudMieDensity) +
        float3(groundFogVerticalOpticalDepth * ((1.0 - mieAsymmetry) * cloudFogDensity));
    const float3 cloudTopDownPenetration =
        evaluateAtmosphericTopDownPenetration(cloudTransportAbove, multiScatterWeight, max(sunZenith, 0.0));
    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 skyTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const float diffuseVisibility = smoothstep(-0.14, 0.22, sunZenith) * eclipseVisibility;

    const float3 sunlitIrradiance =
        (0.92 * referenceSolarIrradianceOverPi) * horizonMask * saturate(sunZenith) * eclipseVisibility * bumpRelief *
            solarLuminosityScale * sunTransmittance +
        (skyTint * cloudTopDownPenetration) *
            (0.18 * referenceSolarIrradianceOverPi * diffuseVisibility * solarLuminosityScale) +
        lowerThermalRadiance * (0.38 * (1.0 - 0.35 * opacity));

    result.radiance = cloudAlbedo * sunlitIrradiance;
    result.opacity = opacity;
    return result;
}
