// Shared volumetric & orbital cloud structures, procedural 3D macro weather field, Coriolis zonal shear,
// vertical cumulus profiles, isotropic Hoskins step dither, and 4-octave Wrenninge multi-scattering phase.
// References: Perlin (2002); Worley (1996); Henyey & Greenstein (1941); Wrenninge (2012, 2013);
// Hoskins (2014); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"

struct VolumetricCloudSample {
    float3 radiance;
    float transmittance;
    float meanHitDistanceMeters;
    bool hitCloudDeck;
};

struct VolumetricCloudDualCrossingSample {
    VolumetricCloudSample nearCrossing;
    VolumetricCloudSample farCrossing;
};

VolumetricCloudSample makeEmptyVolumetricCloudSample() {
    VolumetricCloudSample sample;
    sample.radiance = float3(0.0, 0.0, 0.0);
    sample.transmittance = 1.0;
    sample.meanHitDistanceMeters = -1.0;
    sample.hitCloudDeck = false;
    return sample;
}

VolumetricCloudSample finalizeVolumetricCloudSample(
    float3 accumulatedRadiance, float spanTransmittance, float weightedDistanceSum, float weightSum,
    float fallbackDistanceMeters
) {
    VolumetricCloudSample sample;
    sample.radiance = accumulatedRadiance;
    sample.transmittance = spanTransmittance;
    sample.hitCloudDeck = (weightSum > 1.0e-4) || (spanTransmittance < 0.9999);
    sample.meanHitDistanceMeters = (weightSum > 1.0e-4) ? (weightedDistanceSum / weightSum) : fallbackDistanceMeters;
    return sample;
}

// Couples cloud-base diffuse ambient to the atmosphere's Eddington multiple-scattering dome so horizon cloud bases
// on >1.5 bar planets harmonize with sunlit air while preserving 1-bar Earth cumulus contrast and night invariance.
float3 evaluateVolumetricCloudDiffuseAndThermalScattering(
    float3 multiScatterTint, float3 cloudTopDownPenetration, float3 cloudTwilightWarmth, float multiScatterWeight,
    float diffuseSolarVisibility, float solarLuminosityScale, float heightFraction, bool hasThermalUnderglow,
    float3 lowerThermalRadiance
) {
    const float atmosphericDiffuseCloudFill = multiScatterWeight * 0.26 * (1.0 - 0.35 * heightFraction);
    const float clampedHeightFraction = saturate(heightFraction);
    const float heightAmbientFactor =
        0.045 + atmosphericDiffuseCloudFill +
        0.14 * (clampedHeightFraction > 1.0e-6 ? pow(clampedHeightFraction, 0.92) : 0.0);
    float3 scattering = (multiScatterTint * cloudTopDownPenetration * cloudTwilightWarmth) *
        (heightAmbientFactor * diffuseSolarVisibility * referenceSolarIrradianceOverPi * solarLuminosityScale);
    if (hasThermalUnderglow) {
        scattering += lowerThermalRadiance * (0.42 * (1.0 - 0.65 * heightFraction) * exp(-1.2 * heightFraction));
    }
    return scattering;
}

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

static const float volumetricCloudMesoscaleRepeatMeters = 113000.0;
static const float volumetricCloudMesoscaleInverseRepeatPerMeter = 1.0 / volumetricCloudMesoscaleRepeatMeters;
static const float volumetricCloudMesoscaleTexelMeters = volumetricCloudMesoscaleRepeatMeters / 64.0;
static const float volumetricCloudShapeRepeatMeters = 37000.0;
static const float volumetricCloudShapeInverseRepeatPerMeter = 1.0 / volumetricCloudShapeRepeatMeters;
static const float volumetricCloudShapeTexelMeters = volumetricCloudShapeRepeatMeters / 64.0;
static const float volumetricCloudDetailRepeatMeters = 3200.0;
static const float volumetricCloudDetailInverseRepeatPerMeter = 1.0 / volumetricCloudDetailRepeatMeters;
static const float volumetricCloudDetailTexelMeters = volumetricCloudDetailRepeatMeters / 64.0;

// Fixed exact-orthonormal mutually oblique 3x3 rotation matrices (||M^T M - I|| < 1.3e-7, det = +1, no axis aligned
// to planetary X, Y, or Z) eliminate equatorial/polar slice alignment and periodic tile lockstep across octaves.
static const float3x3 cloudMesoscaleRotationMatrix = float3x3(
     0.6391426, -0.3271208,  0.6960523,
     0.5719799,  0.8071950, -0.1458603,
    -0.5141360,  0.4913534,  0.7030192
);
static const float3x3 cloudShapeRotationMatrix = float3x3(
    -0.3434608,  0.7250983, -0.5968811,
     0.7504756, -0.1702018, -0.6386061,
    -0.5646425, -0.6672809, -0.4857109
);
static const float3x3 cloudDetailRotationMatrix = float3x3(
     0.4106631, -0.8702557, -0.2720493,
     0.2809497,  0.4046260, -0.8702557,
     0.8674232,  0.2809497,  0.4106631
);

// Fast Jarzynski & Olano (2020) PCG3D integer hash (replaces slow SFU sin() across cloud, shadow, and cirrus noise).
float cloudHash31(float3 latticePoint) {
    uint3 state = asuint(int3(latticePoint)) * 1664525u + 1013904223u;
    state.x += state.y * state.z;
    state.y += state.z * state.x;
    state.z += state.x * state.y;
    state ^= state >> 16u;
    state.x += state.y * state.z;
    return float(state.x & 0x00FFFFFFu) * (1.0 / 16777216.0);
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
    const float backLobe = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, -0.26);
    const float forward0 = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, asymmetryOctave0);
    const float phase0 = min(lerp(backLobe, forward0, 0.78), 5.8 * atmosphericInverseFourPi);
    const float phase1 =
        min(evaluateHenyeyGreensteinPhase(cosineScatteringAngle, asymmetryOctave1), 3.6 * atmosphericInverseFourPi);
    const float phase2 = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, asymmetryOctave2);
    const float phase3 = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, asymmetryOctave3);
    return float4(phase0, phase1, phase2, phase3);
}
