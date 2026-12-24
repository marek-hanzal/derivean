// Cloud ray-span macro weather/sunlight initialization and branchless 2-tap solar & lunar light-marching
// with 1-tap directional Worley cauliflower detail relief, 4-octave Wrenninge phase, and Beer-Powder scattering.
// References: Wrenninge (2012, 2013); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/CloudMacroFieldCommon.slang"
#include "world/VolumetricCloudDensity.slang"

struct VolumetricCloudLightingContext {
    float4 sunWrenningePhases;
    float4 moonWrenningePhases;
    float3 normalizedMoonDirection;
    float3 effectiveLunarCloudTint;
    float3 cloudTopDownPenetration;
    float3 cloudTwilightWarmth;
    float3 cloudAlbedo;
    float powderStrength;
    float lowSunUndersideFactor;
    float diffuseSolarVisibility;
    float effectiveLunarGain;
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
    const float forwardAsymmetry = clamp(optics.cloudAlbedoAndPhaseAsymmetry.w, 0.45, 0.84);
    context.sunWrenningePhases = evaluateWrenningeCloudPhases(cosineScatteringAngle, forwardAsymmetry);
    context.powderStrength = lerp(0.76, 0.54, smoothstep(-0.30, 0.50, cosineScatteringAngle));
    context.lowSunUndersideFactor = 1.0 - smoothstep(0.0, 0.20, midpointSolarZenith);
    context.diffuseSolarVisibility = smoothstep(-0.14, 0.24, midpointSolarZenith) * lunarSolarVisibility;

    const float moonDirectionLength = length(moonDirectionUnit);
    context.hasMoon = moonDirectionLength > 1.0e-5;
    context.normalizedMoonDirection =
        context.hasMoon ? (moonDirectionUnit / moonDirectionLength) : float3(0.0, 1.0, 0.0);
    const float midpointMoonZenith = dot(midpointUnitDirection, context.normalizedMoonDirection);
    const float moonHorizonVisibility = smoothstep(-0.04, 0.08, midpointMoonZenith);
    context.effectiveLunarGain =
        (moonDirectionLength > 1.0e-5 && lunarIrradianceScale > 1.0e-4)
            ? (lunarIrradianceScale * moonHorizonVisibility * (1.0 - smoothstep(-0.02, 0.10, midpointSolarZenith)))
            : 0.0;
    context.effectiveLunarCloudTint = float3(0.0, 0.0, 0.0);
    context.enableMoonlitClouds = context.effectiveLunarGain > 1.0e-4;
    if (context.enableMoonlitClouds) {
        const float safeScaleHeightMeters = 1.0 / max(inverseScaleHeight, 1.0e-6);
        const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
        const float3 directMoonTransmittance = atmosphericShellSunTransmittance(
            midpointPosition, midpointRadiusMeters * midpointRadiusMeters, midpointRayleighDensity, midpointMieDensity,
            context.normalizedMoonDirection, 0.0085, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
            unpackedOptics.mieScaleHeightRatio, unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption,
            true, unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters
        );
        const float3 lunarBaseTint =
            lerp(float3(0.84, 0.90, 1.00), float3(1.00, 0.28, 0.08), saturate(lunarEclipseUmbraWeight));
        context.effectiveLunarCloudTint = lunarBaseTint * directMoonTransmittance;
        context.enableMoonlitClouds =
            max(directMoonTransmittance.x, max(directMoonTransmittance.y, directMoonTransmittance.z)) > 1.0e-5;
    }
    context.moonWrenningePhases = context.enableMoonlitClouds
        ? evaluateWrenningeCloudPhases(clamp(dot(viewDirectionUnit, context.normalizedMoonDirection), -1.0, 1.0), forwardAsymmetry)
        : float4(0.0, 0.0, 0.0, 0.0);
    context.cloudTwilightWarmth = lerp(
        lerp(float3(0.76, 0.88, 1.12), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.16, midpointSolarZenith)),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, midpointSolarZenith)),
        unpackedOptics.multiScatterWeight);
    context.cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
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
    float inverseScaleHeight, float inverseMieScaleHeight, UnpackedAtmosphericOptics unpackedOptics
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
    spanState.macroStart = sampleCloudMacroField(rotateDirectionAroundSpinAxis(startUnitDirection, spanState.startShearRotation.x, spanState.startShearRotation.y));
    spanState.macroMidpoint = sampleCloudMacroField(rotateDirectionAroundSpinAxis(midpointUnitDirection, midpointShearRotation.x, midpointShearRotation.y));
    spanState.macroEnd = sampleCloudMacroField(rotateDirectionAroundSpinAxis(endUnitDirection, spanState.endShearRotation.x, spanState.endShearRotation.y));
    const float maximumMacroField = max(max(spanState.macroStart, spanState.macroMidpoint), spanState.macroEnd);
    // Exact upper bound (shapeCharacter <= 1.0 -> max combinedField <= 0.60 * macro + 0.40).
    spanState.hasPossibleClouds = (0.60 * maximumMacroField + 0.40 > rayCoverageThreshold);

    if (spanState.hasPossibleClouds && solarGain > 0.0) {
        const float startAltitudeMeters = max(0.0, startRadiusMeters - planetRadiusMeters);
        const float endAltitudeMeters = max(0.0, endRadiusMeters - planetRadiusMeters);
        spanState.startSunlight = solarGain * atmosphericShellSunTransmittance(
            startPosition, startRadiusSquared, exp(-startAltitudeMeters * inverseScaleHeight),
            exp(-startAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters
        );
        spanState.endSunlight = solarGain * atmosphericShellSunTransmittance(
            endPosition, endRadiusSquared, exp(-endAltitudeMeters * inverseScaleHeight),
            exp(-endAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, true,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters
        );
    }
    return spanState;
}

float marchVolumetricCloudMacroShadowOpticalDepth(
    Sampler3D cloudShapeVolume, float3 sampleShearedPosition, float3 sampleShearedUpDirection,
    float3 shearedLightDirection, float lightHeightSlope, float sampleMacroField, float heightFraction,
    float localDensity, float cloudThicknessMeters, float cloudCoverage, float rayCoverageThreshold,
    float pixelFootprintMeters, float localStepMeters, float initialThicknessFraction, float initialReachFraction,
    float reachGrowthRatio, float firstTapFootprintScale, float secondTapFootprintScale, float baseShadowMipLevel,
    float tapMipStep, float3 mesoscaleWarpMeters, float mesoscaleEnvelope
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

float3 evaluateVolumetricCloudSolarScattering(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume, float3 sampleShearedPosition,
    float3 sampleShearedUpDirection, float3 sampleUpDirection, float3 sunDirectionUnit, float cosineShear,
    float sineShear, float sampleMacroField, float heightFraction, float localDensity, float cloudThicknessMeters,
    float inverseThickness, float cloudCoverage, float rayCoverageThreshold, float peakExtinctionPerMeter,
    float pixelFootprintMeters, float localStepMeters, VolumetricCloudStepState stepState, float transmittance,
    float undersideShadowRelief, float powderStrength, float4 sunWrenningePhases, float3 stepDirectSunlight
) {
    const float sunHeightSlope = dot(sampleUpDirection, sunDirectionUnit) * inverseThickness;
    const float3 shearedSunDirection = rotateDirectionAroundSpinAxis(sunDirectionUnit, cosineShear, sineShear);
    float shadowOpticalDepth = marchVolumetricCloudMacroShadowOpticalDepth(
        cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, shearedSunDirection, sunHeightSlope,
        sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, cloudCoverage, rayCoverageThreshold,
        pixelFootprintMeters, localStepMeters, 0.14, 0.24, 3.0, 2.0, 3.8, stepState.shapeMipLevel + 0.9, 0.95,
        stepState.mesoscaleWarpMeters, stepState.mesoscaleEnvelope
    );
    float detailReliefGain = 1.0;
    if (stepState.detailWeight > 0.05 && transmittance > 0.08) {
        // 1-tap L1-cached sunward Worley floret probe matching primary oblique detail rotation + warp (0 extra fetches).
        const float detailReliefWeight = stepState.detailWeight * smoothstep(0.08, 0.24, transmittance);
        const float3 sunwardDetailCoordinates =
            mul(cloudDetailRotationMatrix, sampleShearedPosition + shearedSunDirection * 240.0 + stepState.detailWarpMeters) *
            volumetricCloudDetailInverseRepeatPerMeter;
        const float sunwardDetailBillow =
            cloudDetailVolume.SampleLevel(sunwardDetailCoordinates, min(stepState.detailMipLevel + 0.25, 6.0)).r;
        const float floretFacingSun = stepState.detailBillow - sunwardDetailBillow;
        shadowOpticalDepth += max(0.0, sunwardDetailBillow - 0.32) *
            (detailReliefWeight * 0.36 * cloudThicknessMeters * localDensity);
        detailReliefGain = clamp(1.0 + floretFacingSun * (0.82 * detailReliefWeight), 0.58, 1.42);
    }
    shadowOpticalDepth *= peakExtinctionPerMeter * undersideShadowRelief;
    const float characteristicOpticalDepth =
        localDensity * peakExtinctionPerMeter * (0.12 * cloudThicknessMeters) + 0.45 * shadowOpticalDepth;
    const float powderFactor = 1.0 - powderStrength * exp(-2.2 * characteristicOpticalDepth);
    const float4 octaveTransmittance = exp(-shadowOpticalDepth * float4(1.0, 0.46, 0.21, 0.08));
    // Strictly unit-sum Wrenninge octave weights paired with physical solar irradiance E_sun = 1.15 * pi plus
    // conservative bounded internal diffuse multi-scattering (keeping sunlit tops strictly <= 1.15 white furnace).
    const float4 octaveWeights = float4(0.535 * powderFactor, 0.267, 0.134, 0.064);
    const float wrenningeScatter = detailReliefGain * dot(octaveTransmittance * octaveWeights, sunWrenningePhases);
    const float internalDiffuseMultiScatter =
        0.50 * (0.5 * (octaveTransmittance.z + octaveTransmittance.w)) * powderFactor * (0.30 + 0.70 * heightFraction);
    return stepDirectSunlight *
        (referenceSolarIrradianceScale * wrenningeScatter +
         referenceSolarIrradianceOverPi * internalDiffuseMultiScatter);
}

float3 evaluateVolumetricCloudLunarScattering(
    Sampler3D cloudShapeVolume, float3 sampleShearedPosition, float3 sampleShearedUpDirection,
    float3 sampleUpDirection, float3 normalizedMoonDirection, float cosineShear, float sineShear,
    float sampleMacroField, float heightFraction, float localDensity, float cloudThicknessMeters,
    float inverseThickness, float cloudCoverage, float rayCoverageThreshold, float peakExtinctionPerMeter,
    float pixelFootprintMeters, float localStepMeters, VolumetricCloudStepState stepState, float4 moonWrenningePhases,
    float effectiveLunarGain, float stepSunEnergy, float3 directLunarCloudTint
) {
    const float moonHeightSlope = dot(sampleUpDirection, normalizedMoonDirection) * inverseThickness;
    const float3 shearedMoonDirection = rotateDirectionAroundSpinAxis(normalizedMoonDirection, cosineShear, sineShear);
    float moonShadowOpticalDepth = marchVolumetricCloudMacroShadowOpticalDepth(
        cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, shearedMoonDirection, moonHeightSlope,
        sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, cloudCoverage, rayCoverageThreshold,
        pixelFootprintMeters, localStepMeters, 0.12, 0.22, 2.6, 2.5, 2.5, stepState.shapeMipLevel + 1.2, 0.90,
        stepState.mesoscaleWarpMeters, stepState.mesoscaleEnvelope
    );
    moonShadowOpticalDepth *= peakExtinctionPerMeter * 1.35;
    const float4 moonOctaveTransmittance = exp(-moonShadowOpticalDepth * float4(1.0, 0.44, 0.19, 0.07));
    const float4 moonOctaveWeights = float4(0.50, 0.28, 0.15, 0.07);
    const float twilightHandOff = 1.0 - smoothstep(0.01, 0.08, stepSunEnergy);
    const float moonAmbientFill = 0.24 + 0.32 * heightFraction;
    return directLunarCloudTint *
        (effectiveLunarGain * twilightHandOff *
         (atmosphericPi * dot(moonOctaveTransmittance * moonOctaveWeights, moonWrenningePhases) + moonAmbientFill));
}
