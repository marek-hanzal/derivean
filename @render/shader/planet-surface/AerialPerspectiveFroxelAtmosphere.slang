// Six-band CIE 1931 spectral atmosphere integration helper for BakeAerialPerspectiveFroxels.comp.slang.
// Precomputes ray-invariant spectral cross-sections and phase functions once per froxel ray, then integrates
// sub-segments incrementally across depth slices without duplicating AtmosphericShellRaymarch.slang.
// References: Hillaire (2020); Bruneton & Neyret (2008); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericSampleSource.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/PlanetaryRayGeometry.slang"

struct FroxelRayAtmosphereConstants {
    UnpackedAtmosphericOptics unpacked;
    float3 shortMieBands;
    float3 shortAbsorptionBands;
    float3 shortMieAndAbsorptionBands;
    float3 longMieBands;
    float3 longAbsorptionBands;
    float3 longMieAndAbsorptionBands;
    float3 shortGroundFogAlbedo;
    float3 longGroundFogAlbedo;
    float3 shortLowerThermal;
    float3 longLowerThermal;
    float planetRadiusMeters;
    float safeScaleHeightMeters;
    float inverseScaleHeight;
    float inverseMieScaleHeight;
    float atmosphereRadiusMeters;
    float solarAngularRadiusRadians;
    float solarLuminosityScale;
    float rayleighPhase;
    float miePhase;
    float fogForwardPhase;
    float aureoleStrength;
    bool includeMieColumn;
    bool hasLocalGroundFog;
    bool hasThermalUnderglow;
    bool hasSolarContribution;
};

FroxelRayAtmosphereConstants buildFroxelRayAtmosphereConstants(
    AerialPerspectiveFroxelBakeUniforms bakeUniforms, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float sunDirectionLength
) {
    FroxelRayAtmosphereConstants constants;
    constants.unpacked = unpackAtmosphericOptics(bakeUniforms.atmosphericOptics);
    constants.shortMieBands = interpolateRgbToShortBands(constants.unpacked.physicalMie);
    constants.shortAbsorptionBands = interpolateRgbToShortBands(constants.unpacked.physicalAbsorption);
    constants.shortMieAndAbsorptionBands = constants.shortMieBands + constants.shortAbsorptionBands;
    constants.longMieBands = interpolateRgbToLongBands(constants.unpacked.physicalMie);
    constants.longAbsorptionBands = interpolateRgbToLongBands(constants.unpacked.physicalAbsorption);
    constants.longMieAndAbsorptionBands = constants.longMieBands + constants.longAbsorptionBands;
    constants.hasLocalGroundFog = constants.unpacked.groundFogExtinctionPerMeter > 1.0e-9;
    constants.shortGroundFogAlbedo =
        constants.hasLocalGroundFog ? interpolateRgbToShortBands(constants.unpacked.groundFogAlbedo) : float3(0.0);
    constants.longGroundFogAlbedo =
        constants.hasLocalGroundFog ? interpolateRgbToLongBands(constants.unpacked.groundFogAlbedo) : float3(0.0);
    constants.hasThermalUnderglow = max(
        constants.unpacked.lowerThermalRadiance.x,
        max(constants.unpacked.lowerThermalRadiance.y, constants.unpacked.lowerThermalRadiance.z)
    ) > 1.0e-5;
    constants.shortLowerThermal = constants.hasThermalUnderglow
        ? resolveLowerThermalShortBands(bakeUniforms.atmosphericOptics, constants.unpacked.lowerThermalRadiance)
        : float3(0.0);
    constants.longLowerThermal = constants.hasThermalUnderglow
        ? resolveLowerThermalLongBands(bakeUniforms.atmosphericOptics, constants.unpacked.lowerThermalRadiance)
        : float3(0.0);
    constants.planetRadiusMeters = max(bakeUniforms.planetRadiusAndPressureParameters.x, 1.0);
    constants.safeScaleHeightMeters = max(bakeUniforms.localSunDirectionAndScaleHeightMeters.w, 1.0);
    constants.inverseScaleHeight = 1.0 / constants.safeScaleHeightMeters;
    constants.inverseMieScaleHeight = constants.inverseScaleHeight / constants.unpacked.mieScaleHeightRatio;
    constants.atmosphereRadiusMeters =
        constants.planetRadiusMeters + atmosphereTopInScaleHeights * constants.safeScaleHeightMeters;
    constants.solarAngularRadiusRadians = max(bakeUniforms.localObserverAndSolarRadiusRadians.w, 0.0);
    constants.solarLuminosityScale = max(bakeUniforms.localCameraRightAndSolarLuminosity.w, 0.0);
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    constants.rayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    constants.miePhase = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, constants.unpacked.mieAsymmetry);
    constants.fogForwardPhase =
        lerp(atmosphericInverseFourPi, min(constants.miePhase, 5.0 * atmosphericInverseFourPi), 0.65);
    constants.aureoleStrength = (0.32 + 0.28 * constants.unpacked.mieAsymmetry) *
        (cosineScatteringAngle > 1.0e-5
             ? pow(cosineScatteringAngle, lerp(4.0, 2.2, constants.unpacked.multiScatterWeight))
             : 0.0);
    constants.includeMieColumn = max(
        constants.unpacked.physicalMieAndAbsorption.x,
        max(constants.unpacked.physicalMieAndAbsorption.y, constants.unpacked.physicalMieAndAbsorption.z)
    ) > 1.0e-7;
    constants.hasSolarContribution = constants.solarLuminosityScale > 0.0 && sunDirectionLength > 1.0e-5;
    return constants;
}

void integrateFroxelSliceSubstep(
    FroxelRayAtmosphereConstants constants, float3 viewDirectionUnit, float3 sunDirectionUnit,
    PlanetaryRayFrame rayFrame, float leftMeters, float rightMeters,
    inout float3 accumulatedShort, inout float3 accumulatedLong,
    inout float3 transmittanceShort, inout float3 transmittanceLong
) {
    const float stepMeters = max(0.0, rightMeters - leftMeters);
    if (stepMeters <= 1.0e-5) {
        return;
    }
    const float midpointMeters = 0.5 * (leftMeters + rightMeters);
    const float radiusSquared = rayFrame.impactDistanceSquared + midpointMeters * midpointMeters;
    const float radiusMeters = sqrt(max(radiusSquared, 1.0));
    const float altitudeMeters = max(0.0, radiusMeters - constants.planetRadiusMeters);
    const float rayleighDensity = exp(-altitudeMeters * constants.inverseScaleHeight);
    const float mieDensity = exp(-altitudeMeters * constants.inverseMieScaleHeight);
    const float fogDensity = constants.hasLocalGroundFog
        ? exp(-altitudeMeters / constants.unpacked.groundFogScaleHeightMeters)
        : 0.0;
    const float fogExtinctionSample = constants.hasLocalGroundFog
        ? (constants.unpacked.groundFogExtinctionPerMeter * fogDensity)
        : 0.0;
    const float rayleighScale = rayleighDensity * constants.inverseScaleHeight;
    const float mieScale = mieDensity * constants.inverseMieScaleHeight;
    const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * midpointMeters;
    const float inverseRadius = 1.0 / max(radiusMeters, 1.0);
    const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseRadius;
    const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

    float4 solarColumnsAndVisibility = float4(0.0, 0.0, 0.0, 0.0);
    float sampleSolarZenith = 0.0;
    float multiScatterScale = 0.0;
    float thinFogFillScale = 0.0;
    float3 tintWarmthRgb = float3(1.0, 1.0, 1.0);
    if (constants.hasSolarContribution) {
        solarColumnsAndVisibility = integrateAtmosphericSunColumns(
            samplePosition, radiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
            constants.solarAngularRadiusRadians, constants.planetRadiusMeters, constants.atmosphereRadiusMeters,
            constants.safeScaleHeightMeters, constants.unpacked.mieScaleHeightRatio, constants.includeMieColumn, true,
            constants.unpacked.groundFogExtinctionPerMeter, constants.unpacked.groundFogScaleHeightMeters
        );
        sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseRadius;
        const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith);
        const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothUpward, constants.unpacked.multiScatterWeight);
        const float solarAureole = constants.aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith);
        multiScatterScale = constants.unpacked.multiScatterWeight * 0.45 *
            (diffuseSolarVisibility * eddingtonGradient + solarAureole) * referenceSolarIrradianceOverPi;
        thinFogFillScale = (1.0 - constants.unpacked.multiScatterWeight) * 0.16 * diffuseSolarVisibility *
            referenceSolarIrradianceOverPi;
        tintWarmthRgb = constants.unpacked.multiScatterTint *
            evaluateDenseTwilightWarmth(sampleSolarZenith, constants.unpacked.multiScatterWeight);
    }

    const float thermalScale = 0.45 * lerp(1.0, 1.22 - 0.64 * smoothUpward, constants.unpacked.multiScatterWeight);
    const float3 shortRayleighExtinction =
        spectralRayleighCrossSectionShort * (constants.unpacked.rayleighOpticalDepth550 * rayleighScale);
    const float3 shortMieExtinction = constants.shortMieBands * mieScale;
    const float3 shortExtinction = shortRayleighExtinction + constants.shortMieAndAbsorptionBands * mieScale +
        float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
    const float3 shortSource = evaluateThreeBandSampleSource(
        spectralRayleighCrossSectionShort, constants.unpacked.rayleighOpticalDepth550, constants.shortMieBands,
        constants.shortAbsorptionBands, constants.shortMieAndAbsorptionBands,
        interpolateRgbToShortBands(tintWarmthRgb), constants.shortGroundFogAlbedo, constants.shortLowerThermal,
        shortRayleighExtinction, shortMieExtinction, shortExtinction, constants.unpacked.groundFogVerticalOpticalDepth,
        constants.unpacked.mieAsymmetry, constants.unpacked.multiScatterWeight, rayleighDensity, mieDensity, fogDensity,
        fogExtinctionSample, constants.hasLocalGroundFog, constants.hasSolarContribution, solarColumnsAndVisibility,
        constants.solarLuminosityScale, sampleSolarZenith, constants.rayleighPhase, constants.miePhase,
        constants.fogForwardPhase, multiScatterScale, thinFogFillScale, constants.hasThermalUnderglow, thermalScale
    );

    const float3 longRayleighExtinction =
        spectralRayleighCrossSectionLong * (constants.unpacked.rayleighOpticalDepth550 * rayleighScale);
    const float3 longMieExtinction = constants.longMieBands * mieScale;
    const float3 longExtinction = longRayleighExtinction + constants.longMieAndAbsorptionBands * mieScale +
        float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
    const float3 longSource = evaluateThreeBandSampleSource(
        spectralRayleighCrossSectionLong, constants.unpacked.rayleighOpticalDepth550, constants.longMieBands,
        constants.longAbsorptionBands, constants.longMieAndAbsorptionBands,
        interpolateRgbToLongBands(tintWarmthRgb), constants.longGroundFogAlbedo, constants.longLowerThermal,
        longRayleighExtinction, longMieExtinction, longExtinction, constants.unpacked.groundFogVerticalOpticalDepth,
        constants.unpacked.mieAsymmetry, constants.unpacked.multiScatterWeight, rayleighDensity, mieDensity, fogDensity,
        fogExtinctionSample, constants.hasLocalGroundFog, constants.hasSolarContribution, solarColumnsAndVisibility,
        constants.solarLuminosityScale, sampleSolarZenith, constants.rayleighPhase, constants.miePhase,
        constants.fogForwardPhase, multiScatterScale, thinFogFillScale, constants.hasThermalUnderglow, thermalScale
    );

    accumulateThreeBandStep(shortExtinction, shortSource, stepMeters, accumulatedShort, transmittanceShort);
    accumulateThreeBandStep(longExtinction, longSource, stepMeters, accumulatedLong, transmittanceLong);
}
