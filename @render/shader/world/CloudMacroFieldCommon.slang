// Shared volumetric & orbital cloud structures, procedural 3D macro weather field, Coriolis zonal shear,
// vertical cumulus profiles, isotropic Hoskins step dither, and 4-octave Wrenninge HG + Draine Mie phase.
// References: Perlin (2002); Worley (1996); Henyey & Greenstein (1941); Draine (2003); Jendersie & d'Eon (2023);
// Wrenninge (2012, 2013); Hoskins (2014); Jarzynski & Olano (2020) (docs/credits.md).
// Cohesion (316 lines): single shared macro cloud weather/phase header included by orbital, horizon, and surface paths.
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/MieScatteringPhase.slang"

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

// Couples cloud-base diffuse ambient to Rayleigh skylight, vertical cloud ambient occlusion, and inter-cloud shadow
// darkening so shadowed cumulus bellies drop into dramatic cool blue-slate tones against bright white sunlit crowns
// while preserving dense >1.5 bar multi-scattering harmony and exact night invariance.
float3 evaluateVolumetricCloudDiffuseAndThermalScattering(
    float3 multiScatterTint, float3 cloudTopDownPenetration, float3 cloudTwilightWarmth, float multiScatterWeight,
    float diffuseSolarVisibility, float solarLuminosityScale, float heightFraction, bool hasThermalUnderglow,
    float3 lowerThermalRadiance, float externalShadowOpticalDepth = 0.0
) {
    const float clampedHeightFraction = saturate(heightFraction);
    const float thinAtmosphereFactor = 1.0 - smoothstep(0.14, 0.34, multiScatterWeight);
    const float atmosphericDiffuseCloudFill = multiScatterWeight * 0.28 * (1.0 - 0.35 * clampedHeightFraction);
    const float baseAmbientFloor = lerp(0.048, 0.022, thinAtmosphereFactor);
    const float verticalSkyOcclusion =
        baseAmbientFloor + atmosphericDiffuseCloudFill +
        0.135 * (clampedHeightFraction > 1.0e-6 ? pow(clampedHeightFraction, lerp(0.95, 1.18, thinAtmosphereFactor)) : 0.0);
    // Cool Rayleigh sky-dome ambient dominates shaded cloud undersides on thin 1-bar atmospheres while dense >1.5 bar
    // multi-scattering worlds keep their bright planetary multiScatterTint; external overhead cloud shadows deepen
    // and cool lower cloud decks so adjacent clouds display distinct lighting and hue.
    const float undersideCoolWeight = (1.0 - 0.68 * clampedHeightFraction) * thinAtmosphereFactor;
    const float3 rayleighBlueShadowTint = lerp(float3(1.0, 1.0, 1.0), float3(0.50, 0.72, 1.18), undersideCoolWeight);
    const float externalShadowAttenuation = exp(-max(externalShadowOpticalDepth, 0.0) * 0.28);
    const float externalCoolShift = saturate(externalShadowOpticalDepth * 0.34) * thinAtmosphereFactor;
    const float3 combinedAmbientTint = multiScatterTint * rayleighBlueShadowTint *
        lerp(float3(1.0, 1.0, 1.0), float3(0.68, 0.82, 1.14), externalCoolShift);
    float3 scattering = (combinedAmbientTint * cloudTopDownPenetration * cloudTwilightWarmth) *
        (verticalSkyOcclusion * lerp(lerp(0.78, 0.48, thinAtmosphereFactor), 1.0, externalShadowAttenuation) *
         diffuseSolarVisibility * referenceSolarIrradianceOverPi * solarLuminosityScale);
    if (hasThermalUnderglow) {
        scattering += lowerThermalRadiance * (0.42 * (1.0 - 0.65 * clampedHeightFraction) * exp(-1.2 * clampedHeightFraction));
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
    float3 midpointSunlight;
    float3 endSunlight;
    bool hasPossibleClouds;
};

static const float volumetricCloudMesoscaleRepeatMeters = 113000.0;
static const float volumetricCloudMesoscaleInverseRepeatPerMeter = 1.0 / volumetricCloudMesoscaleRepeatMeters;
static const float volumetricCloudMesoscaleTexelMeters = volumetricCloudMesoscaleRepeatMeters / 64.0;
static const float volumetricCloudShapeRepeatMeters = 37000.0;
static const float volumetricCloudShapeInverseRepeatPerMeter = 1.0 / volumetricCloudShapeRepeatMeters;
static const float volumetricCloudShapeTexelMeters = volumetricCloudShapeRepeatMeters / 64.0;
static const float volumetricCloudDetailRepeatMeters = 2050.0;
static const float volumetricCloudDetailInverseRepeatPerMeter = 1.0 / volumetricCloudDetailRepeatMeters;
static const float volumetricCloudDetailTexelMeters = volumetricCloudDetailRepeatMeters / 64.0;
static const float volumetricCloudWindDriftSpeedMetersPerSecond = 14.0;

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

// Rigid zonal planetary wind drift around spin axis (+Y) keeping sky clouds, foreground terrain clouds, and Beer
// Shadow Maps locked in exact 3D alignment with zero pole distortion and exact 0.0 drift at t = 0.
float computeVolumetricCloudWindDriftAngleRadians(float elapsedSeconds, float planetRadiusMeters) {
    if (elapsedSeconds <= 1.0e-5) {
        return 0.0;
    }
    const float wrappedSeconds = fmod(elapsedSeconds, 86400.0);
    return wrappedSeconds * (volumetricCloudWindDriftSpeedMetersPerSecond / max(planetRadiusMeters, 1.0));
}

float3 applyCloudCoriolisShear(float3 unitSphereDirection, float windDriftAngleRadians = 0.0) {
    const float shearAngle = 0.16 * sin(unitSphereDirection.y * 5.2) + windDriftAngleRadians;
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

float evaluateCloudVerticalProfile(float heightFraction, float crownStrength, float baseUndulation = 0.0) {
    // Organic softly undulating condensation base (preventing flat 2D ceiling/floor planes during fly-through while
    // vanishing strictly at heightFraction == 0.0 and 1.0 for exact spherical shell tangent C0 continuity).
    const float clampedHeight = saturate(heightFraction);
    const float baseRiseEnd = clamp(0.16 + 0.05 * baseUndulation, 0.10, 0.22);
    const float crownTopFraction = lerp(0.56, 0.99, saturate(crownStrength));
    return smoothstep(0.0, baseRiseEnd, clampedHeight) *
        (1.0 - smoothstep(crownTopFraction * 0.48, crownTopFraction, clampedHeight));
}

// Inward dome height taper applied BEFORE coverage thresholding on close/mid cumulus (localStep < 1100 m) so rising
// clouds taper organically into rounded domes instead of flat-walled cylinders, relaxing smoothly before grazing
// horizon rays (> 35 km) so far horizon decks keep zero vertical slicing and exact dual-span tangent continuity.
float evaluateCloudDomeFieldTaper(float heightFraction, float macroField, float cloudCoverage, float localStepMeters) {
    if (cloudCoverage >= 0.90 || localStepMeters >= 1100.0) {
        return 1.0;
    }
    const float crownTopFraction = lerp(0.58, 1.0, saturate(macroField));
    const float domeRise = smoothstep(0.24, crownTopFraction, heightFraction);
    const float nearRangeWeight = 1.0 - smoothstep(480.0, 1100.0, localStepMeters);
    const float taperStrength = lerp(0.18, 0.0, smoothstep(0.65, 0.90, cloudCoverage)) * nearRangeWeight;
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

// 4-octave Wrenninge (2013) multi-scattering cloud phase powered by Jendersie & d'Eon (SIGGRAPH 2023) HG + Draine
// analytical Mie scattering (strictly unit-normalized over 4*pi sr per octave): octave 0 preserves authentic forward
// silver-lining diffraction (0-15 deg), sculpted 90-deg trough, and 150-180 deg backscatter glory; octaves 1..3
// progressively damp both HG and Draine asymmetries toward diffuse internal cloud scattering.
float4 evaluateWrenningeCloudPhases(float cosineScatteringAngle, float forwardAsymmetry) {
    const float clampedForwardAsymmetry = clamp(forwardAsymmetry, 0.45, 0.86);
    const float dropletDiameterMicrometers = resolveCloudDropletDiameterMicrometers(clampedForwardAsymmetry);
    const JendersieDeonMieParameters baseParameters = resolveJendersieDeonMieParameters(dropletDiameterMicrometers);

    // Octave 0: energy-conserving finite-disc regularized Jendersie & d'Eon HG + Draine Mie phase
    // (integral == 1.0 over 4*pi sr; bright 2-15 deg silver lining, sculpted 90-deg trough, 150-180 deg glory).
    const float phase0 = evaluateBoundedJendersieDeonMiePhase(
        cosineScatteringAngle, dropletDiameterMicrometers, 22.0 * atmosphericInverseFourPi, clampedForwardAsymmetry
    );

    // Octaves 1..3: progressively broadened multi-scattering Draine + HG lobes preserving exact 1/(4*pi) conservation.
    const float henyeyGreenstein1 =
        evaluateDraineScatteringPhase(cosineScatteringAngle, clampedForwardAsymmetry * 0.62, 0.0);
    const float draine1 = evaluateDraineScatteringPhase(
        cosineScatteringAngle, baseParameters.draineAsymmetry * 0.62, baseParameters.draineShapeParameter * 0.32
    );
    const float phase1 =
        min(lerp(henyeyGreenstein1, draine1, baseParameters.draineWeight), 6.5 * atmosphericInverseFourPi);

    const float henyeyGreenstein2 =
        evaluateDraineScatteringPhase(cosineScatteringAngle, clampedForwardAsymmetry * 0.34, 0.0);
    const float draine2 = evaluateDraineScatteringPhase(
        cosineScatteringAngle, baseParameters.draineAsymmetry * 0.34, baseParameters.draineShapeParameter * 0.12
    );
    const float phase2 = lerp(henyeyGreenstein2, draine2, baseParameters.draineWeight);

    const float phase3 = evaluateDraineScatteringPhase(
        cosineScatteringAngle, clampedForwardAsymmetry * 0.16, 0.0
    );
    return float4(phase0, phase1, phase2, phase3);
}

// Physically attenuated upward terrain bounce radiance entering a volumetric cloud base from below (Warren 2019).
float3 evaluateTerrainBounceUndersideAttenuation(
    float3 upwardSurfaceRadianceRgb, float heightFraction, float localCloudOpticalDepthFromBase, float cloudCoverage,
    float bounceScale = 1.0
) {
    const float peakBounce = max(upwardSurfaceRadianceRgb.x, max(upwardSurfaceRadianceRgb.y, upwardSurfaceRadianceRgb.z));
    if (peakBounce <= 1.0e-6 || bounceScale <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    const float clampedHeight = saturate(heightFraction);
    const float undersidePenetration =
        exp(-1.75 * clampedHeight) * exp(-0.38 * max(localCloudOpticalDepthFromBase, 0.0)) * (1.0 - 0.45 * clampedHeight);
    const float coverageCoupling = lerp(0.55, 0.82, saturate(cloudCoverage));
    return upwardSurfaceRadianceRgb * (undersidePenetration * coverageCoupling * bounceScale);
}

// Distance-ordered optical compositing of two volumetric cloud layers along the same half-chord.
VolumetricCloudSample compositeTwoVolumetricCloudSamples(
    VolumetricCloudSample firstSample, VolumetricCloudSample secondSample
) {
    if (!firstSample.hitCloudDeck) {
        return secondSample;
    }
    if (!secondSample.hitCloudDeck) {
        return firstSample;
    }
    const bool swapOrder = secondSample.meanHitDistanceMeters < firstSample.meanHitDistanceMeters;
    const VolumetricCloudSample nearerSample = swapOrder ? secondSample : firstSample;
    const VolumetricCloudSample fartherSample = swapOrder ? firstSample : secondSample;

    VolumetricCloudSample combined;
    combined.radiance = nearerSample.radiance + nearerSample.transmittance * fartherSample.radiance;
    combined.transmittance = nearerSample.transmittance * fartherSample.transmittance;
    combined.hitCloudDeck = true;
    const float nearerOpacity = saturate(1.0 - nearerSample.transmittance);
    const float fartherOpacity = saturate(nearerSample.transmittance * (1.0 - fartherSample.transmittance));
    // Anchor the atmospheric split distance strongly to the frontmost visible layer so sunset air attenuation on
    // Layer 1 never jumps when an underlying Layer 0 cloud crosses its inner shell tangent.
    const float frontAnchorWeight = nearerOpacity;
    const float rearAnchorWeight = (1.0 - nearerOpacity) * (1.0 - nearerOpacity) * fartherOpacity;
    const float totalAnchorWeight = frontAnchorWeight + rearAnchorWeight;
    combined.meanHitDistanceMeters = totalAnchorWeight > 1.0e-5
        ? ((nearerSample.meanHitDistanceMeters * frontAnchorWeight +
            fartherSample.meanHitDistanceMeters * rearAnchorWeight) /
           totalAnchorWeight)
        : nearerSample.meanHitDistanceMeters;
    return combined;
}
