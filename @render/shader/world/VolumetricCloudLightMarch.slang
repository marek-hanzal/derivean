// Cohesive cloud ray-span macro weather/sunlight initialization and 5-tap solar + 2-tap lunar light-marching
// helper (327 lines) with 1-tap Worley cauliflower detail relief, forward-unclamped HG+Draine silver lining,
// distant inter-cloud neighbor shadowing, and Beer-Powder multi-scattering contrast.
// References: Wrenninge (2012, 2013); Schneider & Vos (2015); Schneider (2017, 2023 Nubis) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/CloudMacroFieldCommon.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/VolumetricCloudDensity.slang"

struct VolumetricCloudLightingContext {
    half4 sunWrenningePhases;
    half4 moonWrenningePhases;
    float3 normalizedMoonDirection;
    half3 effectiveLunarCloudTint;
    float3 cloudTopDownPenetration;
    float3 cloudTwilightWarmth;
    half3 cloudAlbedo;
    half powderStrength;
    half lowSunUndersideFactor;
    float diffuseSolarVisibility;
    half effectiveLunarGain;
    bool hasMoon;
    bool enableMoonlitClouds;
    bool hasThermalUnderglow;
};

VolumetricCloudLightingContext prepareVolumetricCloudLightingContext(
    float3 midpointPosition, float midpointRadiusMeters, float planetRadiusMeters, float inverseScaleHeight,
    float inverseMieScaleHeight, float3 viewDirectionUnit, float3 sunDirectionUnit, float3 moonDirectionUnit,
    float lunarIrradianceScale, float lunarSolarVisibility, AtmosphericOpticalUniforms optics,
    UnpackedAtmosphericOptics unpackedOptics, float lunarEclipseUmbraWeight = 0.0
) {
    VolumetricCloudLightingContext context;
    const float3 midpointUnitDirection = midpointPosition / max(midpointRadiusMeters, 1.0);
    const float midpointSolarZenith = dot(midpointUnitDirection, sunDirectionUnit);
    const float midpointAltitudeMeters = max(0.0, midpointRadiusMeters - planetRadiusMeters);
    const float midpointRayleighDensity = exp(-midpointAltitudeMeters * inverseScaleHeight);
    const float midpointMieDensity = exp(-midpointAltitudeMeters * inverseMieScaleHeight);
    context.cloudTopDownPenetration = evaluateSpectralAtmosphericTopDownPenetrationRgb(
        unpackedOptics, midpointRayleighDensity, midpointMieDensity,
        exp(-midpointAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters), max(midpointSolarZenith, 0.0)
    );
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(optics.cloudAlbedoAndPhaseAsymmetry.w, 0.45, 0.88);
    context.sunWrenningePhases = half4(clamp(
        evaluateWrenningeCloudPhases(cosineScatteringAngle, forwardAsymmetry), float4(0.0), float4(65000.0)));
    // Schneider & Vos (2015) Beer-Powder effect creates deep sculpted crevices when looking away/sideways from the Sun,
    // fading cleanly to 0.0 in the forward hemisphere so thin sunlit cloud edges blaze at 100% HG+Draine silver lining.
    context.powderStrength = half(lerp(0.86, 0.0, smoothstep(-0.15, 0.55, cosineScatteringAngle)));
    context.lowSunUndersideFactor = half(1.0 - smoothstep(0.0, 0.20, midpointSolarZenith));
    context.diffuseSolarVisibility = smoothstep(-0.14, 0.24, midpointSolarZenith) * lunarSolarVisibility;

    const float moonDirectionLength = length(moonDirectionUnit);
    context.hasMoon = moonDirectionLength > 1.0e-5;
    context.normalizedMoonDirection =
        context.hasMoon ? (moonDirectionUnit / moonDirectionLength) : float3(0.0, 1.0, 0.0);
    const float midpointMoonZenith = dot(midpointUnitDirection, context.normalizedMoonDirection);
    const float moonHorizonVisibility = smoothstep(-0.04, 0.08, midpointMoonZenith);
    const float rawLunarGain =
        (moonDirectionLength > 1.0e-5 && lunarIrradianceScale > 1.0e-4)
            ? (lunarIrradianceScale * moonHorizonVisibility * (1.0 - smoothstep(-0.02, 0.10, midpointSolarZenith)))
            : 0.0;
    context.effectiveLunarGain = clampScalarToSafeHalf(rawLunarGain, 0.0, maximumSafeHalfFloatRadiance);
    context.effectiveLunarCloudTint = half3(0.0h, 0.0h, 0.0h);
    context.enableMoonlitClouds = rawLunarGain > 1.0e-4;
    if (context.enableMoonlitClouds) {
        const float safeScaleHeightMeters = 1.0 / max(inverseScaleHeight, 1.0e-6);
        const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
        const float3 directMoonTransmittance = atmosphericShellSunTransmittance(
            midpointPosition, midpointRadiusMeters * midpointRadiusMeters, midpointRayleighDensity, midpointMieDensity,
            context.normalizedMoonDirection, 0.0085, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
            unpackedOptics.mieScaleHeightRatio, unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption,
            true, unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
            unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
            unpackedOptics.stratosphericOzoneHalfWidthMeters
        );
        const half3 lunarBaseTint =
            lerp(half3(0.84h, 0.90h, 1.00h), half3(1.00h, 0.28h, 0.08h), half(saturate(lunarEclipseUmbraWeight)));
        context.effectiveLunarCloudTint = lunarBaseTint * half3(saturate(directMoonTransmittance));
        context.enableMoonlitClouds =
            max(directMoonTransmittance.x, max(directMoonTransmittance.y, directMoonTransmittance.z)) > 1.0e-5;
    }
    context.moonWrenningePhases = context.enableMoonlitClouds
        ? half4(clamp(
              evaluateWrenningeCloudPhases(clamp(dot(viewDirectionUnit, context.normalizedMoonDirection), -1.0, 1.0),
                                           forwardAsymmetry),
              float4(0.0), float4(65000.0)))
        : half4(0.0h, 0.0h, 0.0h, 0.0h);
    context.cloudTwilightWarmth = lerp(
        lerp(float3(0.76, 0.88, 1.12), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.16, midpointSolarZenith)),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, midpointSolarZenith)),
        unpackedOptics.multiScatterWeight);
    context.cloudAlbedo = clampLinearRadianceToSafeHalf3(optics.cloudAlbedoAndPhaseAsymmetry.xyz);
    context.hasThermalUnderglow =
        max(unpackedOptics.lowerThermalRadiance.x, max(unpackedOptics.lowerThermalRadiance.y, unpackedOptics.lowerThermalRadiance.z)) > 1.0e-5;
    return context;
}

// Pre-samples the 265-980 km macro weather field, Coriolis shear rotation, and 2-point solar transmittance for one
// continuous ray span [spanEntryRayMeters, spanExitRayMeters] in a compact register-friendly payload.
ActiveCloudSpanState buildActiveCloudSpanState(
    float3 closestPointMeters, float3 viewDirectionUnit, float spanEntryRayMeters, float spanExitRayMeters,
    float planetRadiusMeters, float rayCoverageThreshold, float solarGain, float3 sunDirectionUnit,
    float solarAngularRadiusRadians, float atmosphereRadiusMeters, float safeScaleHeightMeters,
    float inverseScaleHeight, float inverseMieScaleHeight, UnpackedAtmosphericOptics unpackedOptics,
    float windDriftAngleRadians = 0.0
) {
    ActiveCloudSpanState spanState;
    spanState.startSunlight = float3(0.0, 0.0, 0.0);
    spanState.midpointSunlight = float3(0.0, 0.0, 0.0);
    spanState.endSunlight = float3(0.0, 0.0, 0.0);

    const float spanMidpointRayMeters = 0.5 * (spanEntryRayMeters + spanExitRayMeters);
    const float3 startPosition = closestPointMeters + viewDirectionUnit * spanEntryRayMeters;
    const float3 midpointPosition = closestPointMeters + viewDirectionUnit * spanMidpointRayMeters;
    const float3 endPosition = closestPointMeters + viewDirectionUnit * spanExitRayMeters;

    const float startRadiusSquared = dot(startPosition, startPosition);
    const float startRadiusMeters = sqrt(startRadiusSquared);
    const float midpointRadiusSquared = dot(midpointPosition, midpointPosition);
    const float midpointRadiusMeters = sqrt(midpointRadiusSquared);
    const float endRadiusSquared = dot(endPosition, endPosition);
    const float endRadiusMeters = sqrt(endRadiusSquared);

    const float3 startUnitDirection = startPosition / max(startRadiusMeters, 1.0);
    const float3 midpointUnitDirection = midpointPosition / max(midpointRadiusMeters, 1.0);
    const float3 endUnitDirection = endPosition / max(endRadiusMeters, 1.0);
    const float startShearAngle = 0.16 * sin(startUnitDirection.y * 5.2) + windDriftAngleRadians;
    const float endShearAngle = 0.16 * sin(endUnitDirection.y * 5.2) + windDriftAngleRadians;
    spanState.startShearRotation = float2(cos(startShearAngle), sin(startShearAngle));
    spanState.endShearRotation = float2(cos(endShearAngle), sin(endShearAngle));
    const float2 midpointShearRotation = normalize(spanState.startShearRotation + spanState.endShearRotation);
    spanState.macroStart = sampleCloudMacroField(rotateDirectionAroundSpinAxis(startUnitDirection, spanState.startShearRotation.x, spanState.startShearRotation.y));
    spanState.macroMidpoint = sampleCloudMacroField(rotateDirectionAroundSpinAxis(midpointUnitDirection, midpointShearRotation.x, midpointShearRotation.y));
    spanState.macroEnd = sampleCloudMacroField(rotateDirectionAroundSpinAxis(endUnitDirection, spanState.endShearRotation.x, spanState.endShearRotation.y));
    const float maximumMacroField = max(max(spanState.macroStart, spanState.macroMidpoint), spanState.macroEnd);
    // Exact upper bound (shapeCharacter <= 1.0 -> max combinedField <= 0.48 * macro + 0.52).
    spanState.hasPossibleClouds = (0.48 * maximumMacroField + 0.52 > rayCoverageThreshold);

    if (spanState.hasPossibleClouds && solarGain > 0.0) {
        const float startAltitudeMeters = max(0.0, startRadiusMeters - planetRadiusMeters);
        const float midpointAltitudeMeters = max(0.0, midpointRadiusMeters - planetRadiusMeters);
        const float endAltitudeMeters = max(0.0, endRadiusMeters - planetRadiusMeters);
        spanState.startSunlight = solarGain * atmosphericShellSunTransmittance(
            startPosition, startRadiusSquared, exp(-startAltitudeMeters * inverseScaleHeight),
            exp(-startAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
            unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
            unpackedOptics.stratosphericOzoneHalfWidthMeters
        );
        spanState.midpointSunlight = solarGain * atmosphericShellSunTransmittance(
            midpointPosition, midpointRadiusSquared, exp(-midpointAltitudeMeters * inverseScaleHeight),
            exp(-midpointAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
            unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
            unpackedOptics.stratosphericOzoneHalfWidthMeters
        );
        spanState.endSunlight = solarGain * atmosphericShellSunTransmittance(
            endPosition, endRadiusSquared, exp(-endAltitudeMeters * inverseScaleHeight),
            exp(-endAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
            unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
            unpackedOptics.stratosphericOzoneHalfWidthMeters
        );
    }
    return spanState;
}

float marchVolumetricCloudMacroShadowOpticalDepth(
    Sampler3D<half4> cloudShapeVolume, float3 sampleShearedPosition, float3 sampleShearedUpDirection,
    float3 shearedLightDirection, float lightHeightSlope, float sampleMacroField, float heightFraction,
    float localDensity, float cloudThicknessMeters, float cloudCoverage, float rayCoverageThreshold,
    float pixelFootprintMeters, float localStepMeters, float initialThicknessFraction, float initialReachFraction,
    float reachGrowthRatio, float firstTapFootprintScale, float secondTapFootprintScale, float baseShadowMipLevel,
    float tapMipStep, float3 mesoscaleWarpMeters, half mesoscaleEnvelope
) {
    float shadowOpticalDepth = localDensity * (initialThicknessFraction * cloudThicknessMeters);
    float shadowReachMeters = initialReachFraction * cloudThicknessMeters;
    float shadowTraveledMeters = 0.0;
    [unroll]
    for (int shadowTapIndex = 0; shadowTapIndex < 2; ++shadowTapIndex) {
        const float tapDistanceMeters = shadowTraveledMeters + shadowReachMeters * 0.72;
        const float shadowHeight = saturate(heightFraction + lightHeightSlope * tapDistanceMeters);
        const float footprintScale = shadowTapIndex == 0 ? firstTapFootprintScale : secondTapFootprintScale;
        const float shadowDensity = evaluateVolumetricCloudShadowDensity3D(
            cloudShapeVolume, sampleShearedPosition + shearedLightDirection * tapDistanceMeters,
            sampleShearedUpDirection, sampleMacroField, shadowHeight, cloudCoverage, rayCoverageThreshold,
            max(pixelFootprintMeters * footprintScale, localStepMeters * 0.85), localStepMeters,
            baseShadowMipLevel + float(shadowTapIndex) * tapMipStep, mesoscaleWarpMeters, mesoscaleEnvelope
        );
        shadowOpticalDepth += shadowDensity * shadowReachMeters;
        shadowTraveledMeters += shadowReachMeters;
        shadowReachMeters *= reachGrowthRatio;
    }
    return shadowOpticalDepth;
}

// 4-tap exponential sun light-march capturing local turret self-shadowing (taps 0..1), cloud body attenuation
// (tap 2), and distant inter-cloud neighbor shadowing up to ~1.7 cloud thicknesses away (tap 3).
float marchVolumetricCloudSolarShadowOpticalDepth(
    Sampler3D<half4> cloudShapeVolume, float3 sampleShearedPosition, float3 sampleShearedUpDirection,
    float3 shearedLightDirection, float lightHeightSlope, float sampleMacroField, float heightFraction,
    float localDensity, float cloudThicknessMeters, float cloudCoverage, float rayCoverageThreshold,
    float pixelFootprintMeters, float localStepMeters, float baseShadowMipLevel, float3 mesoscaleWarpMeters,
    half mesoscaleEnvelope
) {
    static const float tapFractions[4] = {0.07, 0.20, 0.48, 1.25};
    static const float tapWeights[4] = {0.08, 0.15, 0.25, 0.30};
    static const float tapMipOffsets[4] = {0.35, 0.85, 1.45, 2.15};

    float shadowOpticalDepth = localDensity * (0.06 * cloudThicknessMeters);
    [unroll]
    for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
        const float tapDistanceMeters = tapFractions[tapIndex] * cloudThicknessMeters;
        const float shadowHeight = heightFraction + lightHeightSlope * tapDistanceMeters;
        if (shadowHeight <= 1.0e-4 || shadowHeight >= 0.9999) {
            continue;
        }
        const float tapFootprintMeters =
            max(pixelFootprintMeters * (1.35 + 0.80 * float(tapIndex)), localStepMeters * 0.80);
        const float shadowDensity = evaluateVolumetricCloudShadowDensity3D(
            cloudShapeVolume, sampleShearedPosition + shearedLightDirection * tapDistanceMeters,
            sampleShearedUpDirection, sampleMacroField, shadowHeight, cloudCoverage, rayCoverageThreshold,
            tapFootprintMeters, localStepMeters, baseShadowMipLevel + tapMipOffsets[tapIndex], mesoscaleWarpMeters,
            mesoscaleEnvelope
        );
        shadowOpticalDepth += shadowDensity * (tapWeights[tapIndex] * cloudThicknessMeters);
    }
    return shadowOpticalDepth;
}

half3 evaluateVolumetricCloudSolarScattering(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, float3 sampleShearedPosition,
    float3 sampleShearedUpDirection, float3 sampleUpDirection, float3 sunDirectionUnit, float cosineShear,
    float sineShear, float sampleMacroField, float heightFraction, float localDensity, float cloudThicknessMeters,
    float inverseThickness, float cloudCoverage, float rayCoverageThreshold, float peakExtinctionPerMeter,
    float pixelFootprintMeters, float localStepMeters, VolumetricCloudStepState stepState, float transmittance,
    half undersideShadowRelief, half powderStrength, half4 sunWrenningePhases, float3 stepDirectSunlight,
    float multiScatterWeight = 0.0, float extraExternalShadowOpticalDepth = 0.0
) {
    const float sunHeightSlope = dot(sampleUpDirection, sunDirectionUnit) * inverseThickness;
    const float3 shearedSunDirection = rotateDirectionAroundSpinAxis(sunDirectionUnit, cosineShear, sineShear);
    float shadowOpticalDepth = marchVolumetricCloudSolarShadowOpticalDepth(
        cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, shearedSunDirection, sunHeightSlope,
        sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, cloudCoverage, rayCoverageThreshold,
        pixelFootprintMeters, localStepMeters, float(stepState.shapeMipLevel), stepState.mesoscaleWarpMeters,
        stepState.mesoscaleEnvelope
    );
    half detailReliefGain = half(1.0h);
    if (stepState.detailWeight > half(0.05h) && transmittance > 0.06) {
        // 1-tap L1-cached sunward Worley cauliflower floret probe sculpting sunlit broccoli domes vs dark crevices.
        const half detailReliefWeight = stepState.detailWeight *
            half(smoothstep(0.06, 0.22, transmittance) * (1.0 - smoothstep(35.0, 110.0, pixelFootprintMeters)));
        if (detailReliefWeight > half(0.02h)) {
            const float3 sunwardDetailCoordinates =
                mul(cloudDetailRotationMatrix, sampleShearedPosition + shearedSunDirection * 135.0 + stepState.detailWarpMeters) *
                volumetricCloudDetailInverseRepeatPerMeter;
            const half2 sunwardDetailSample =
                cloudDetailVolume.SampleLevel(sunwardDetailCoordinates, min(float(stepState.detailMipLevel) + 0.55, 5.0)).rg;
            const half sunwardDetailBillow = half(0.75h) * sunwardDetailSample.r + half(0.25h) * sunwardDetailSample.g;
            const half floretFacingSun = stepState.detailBillow - sunwardDetailBillow;
            shadowOpticalDepth += float(max(half(0.0h), sunwardDetailBillow - half(0.28h)) * detailReliefWeight) *
                (0.21 * cloudThicknessMeters * localDensity);
            detailReliefGain = clamp(half(1.0h) + floretFacingSun * (half(0.64h) * detailReliefWeight), half(0.70h), half(1.30h));
        }
    }
    const half scaledShadowOpticalDepth = clampScalarToSafeHalf(
        shadowOpticalDepth * peakExtinctionPerMeter * float(undersideShadowRelief) +
            max(extraExternalShadowOpticalDepth, 0.0),
        0.0, 32.0
    );
    const half characteristicOpticalDepth =
        clampScalarToSafeHalf(localDensity * peakExtinctionPerMeter * (0.10 * cloudThicknessMeters), 0.0, 32.0) +
        half(0.42h) * scaledShadowOpticalDepth;
    const half powderFactor = half(1.0h) - powderStrength * exp(half(-2.4h) * characteristicOpticalDepth);
    // Physically grounded 4-octave Wrenninge multi-scattering: thin-atmosphere cumulus bellies (multiScatterWeight ~ 0.1)
    // darken into dramatic sculpted shadows against bright sunlit crowns & blazing HG+Draine silver lining, while
    // optically thicker >1.5 bar multi-scattering worlds fill shaded undersides smoothly to harmonize with the horizon.
    const half4 octaveTransmittance = exp(-scaledShadowOpticalDepth * half4(1.0h, 0.42h, 0.18h, 0.06h));
    const half4 octaveWeights = half4(half(0.58h) * powderFactor, half(0.25h), half(0.11h), half(0.06h));
    const half wrenningeScatter = detailReliefGain * dot(octaveTransmittance * octaveWeights, sunWrenningePhases);
    const half diffuseMultiScatterScale =
        lerp(half(0.19h), half(0.74h), half(smoothstep(0.14, 0.34, multiScatterWeight)));
    const half internalDiffuseMultiScatter =
        diffuseMultiScatterScale * (half(0.42h) * octaveTransmittance.z + half(0.58h) * octaveTransmittance.w) *
        powderFactor * (half(0.24h) + half(0.76h) * half(saturate(heightFraction)));
    const float scalarScattering =
        referenceSolarIrradianceScale * float(wrenningeScatter) +
        referenceSolarIrradianceOverPi * float(internalDiffuseMultiScatter);
    return clampLinearRadianceToSafeHalf3(stepDirectSunlight * scalarScattering);
}

half3 evaluateVolumetricCloudLunarScattering(
    Sampler3D<half4> cloudShapeVolume, float3 sampleShearedPosition, float3 sampleShearedUpDirection,
    float3 sampleUpDirection, float3 normalizedMoonDirection, float cosineShear, float sineShear,
    float sampleMacroField, float heightFraction, float localDensity, float cloudThicknessMeters,
    float inverseThickness, float cloudCoverage, float rayCoverageThreshold, float peakExtinctionPerMeter,
    float pixelFootprintMeters, float localStepMeters, VolumetricCloudStepState stepState, half4 moonWrenningePhases,
    half effectiveLunarGain, float stepSunEnergy, half3 directLunarCloudTint
) {
    const float moonHeightSlope = dot(sampleUpDirection, normalizedMoonDirection) * inverseThickness;
    const float3 shearedMoonDirection = rotateDirectionAroundSpinAxis(normalizedMoonDirection, cosineShear, sineShear);
    float moonShadowOpticalDepth = marchVolumetricCloudMacroShadowOpticalDepth(
        cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, shearedMoonDirection, moonHeightSlope,
        sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, cloudCoverage, rayCoverageThreshold,
        pixelFootprintMeters, localStepMeters, 0.12, 0.22, 2.6, 2.5, 2.5, float(stepState.shapeMipLevel) + 1.2, 0.90,
        stepState.mesoscaleWarpMeters, stepState.mesoscaleEnvelope
    );
    const half scaledMoonShadowDepth =
        clampScalarToSafeHalf(moonShadowOpticalDepth * peakExtinctionPerMeter * 0.72, 0.0, 32.0);
    const half4 moonOctaveTransmittance = exp(-scaledMoonShadowDepth * half4(1.0h, 0.44h, 0.19h, 0.07h));
    const half4 moonOctaveWeights = half4(0.46h, 0.30h, 0.16h, 0.08h);
    const half twilightHandOff = half(1.0 - smoothstep(0.01, 0.08, stepSunEnergy));
    const half moonAmbientFill = half(0.28h) + half(0.36h) * half(heightFraction);
    const half lunarWeight = effectiveLunarGain * twilightHandOff *
        (half(atmosphericPi) * dot(moonOctaveTransmittance * moonOctaveWeights, moonWrenningePhases) + moonAmbientFill);
    return clampLinearRadianceToSafeHalf3(float3(directLunarCloudTint) * float(lunarWeight));
}
