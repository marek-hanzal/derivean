// Eight-band [380, 740] nm CIE 1931 spectral atmosphere integration helper for BakeAerialPerspectiveFroxels.comp.slang.
// Precomputes ray-invariant spectral cross-sections and phase functions once per froxel ray, then integrates
// sub-segments incrementally across depth slices without duplicating AtmosphericShellRaymarch.slang.
// References: Hillaire (2020); Bruneton & Neyret (2008); Burkholder & Talukdar (1994); Lee (2015);
// Lynch & Livingston (2001); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericSampleSource.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/MieScatteringPhase.slang"
#include "world/PlanetaryRayGeometry.slang"

struct FroxelRayAtmosphereConstants {
    UnpackedAtmosphericOptics unpacked;
    float4 shortMieBands;
    float4 shortAbsorptionBands;
    float4 shortMieAndAbsorptionBands;
    float4 longMieBands;
    float4 longAbsorptionBands;
    float4 longMieAndAbsorptionBands;
    float4 shortGroundFogAlbedo;
    float4 longGroundFogAlbedo;
    float4 shortLowerThermal;
    float4 longLowerThermal;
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
    bool hasStratosphericOzone;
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
    constants.hasStratosphericOzone = constants.unpacked.stratosphericOzoneColumnScale > 1.0e-7 &&
        constants.unpacked.stratosphericOzoneHalfWidthMeters > 1.0;
    constants.hasLocalGroundFog = constants.unpacked.groundFogExtinctionPerMeter > 1.0e-9;
    constants.shortGroundFogAlbedo = constants.hasLocalGroundFog
        ? interpolateRgbToShortBands(constants.unpacked.groundFogAlbedo)
        : float4(0.0, 0.0, 0.0, 0.0);
    constants.longGroundFogAlbedo = constants.hasLocalGroundFog
        ? interpolateRgbToLongBands(constants.unpacked.groundFogAlbedo)
        : float4(0.0, 0.0, 0.0, 0.0);
    constants.hasThermalUnderglow = max(
        constants.unpacked.lowerThermalRadiance.x,
        max(constants.unpacked.lowerThermalRadiance.y, constants.unpacked.lowerThermalRadiance.z)
    ) > 1.0e-5;
    constants.shortLowerThermal = constants.hasThermalUnderglow
        ? resolveLowerThermalShortBands(bakeUniforms.atmosphericOptics, constants.unpacked.lowerThermalRadiance)
        : float4(0.0, 0.0, 0.0, 0.0);
    constants.longLowerThermal = constants.hasThermalUnderglow
        ? resolveLowerThermalLongBands(bakeUniforms.atmosphericOptics, constants.unpacked.lowerThermalRadiance)
        : float4(0.0, 0.0, 0.0, 0.0);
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
    constants.miePhase = evaluateAtmosphericMieScatteringPhase(
        cosineScatteringAngle, constants.unpacked.mieAsymmetry, 8.5 * atmosphericInverseFourPi
    );
    constants.fogForwardPhase =
        lerp(atmosphericInverseFourPi, min(constants.miePhase, 5.5 * atmosphericInverseFourPi), 0.65);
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
    inout float4 accumulatedShort, inout float4 accumulatedLong,
    inout float4 transmittanceShort, inout float4 transmittanceLong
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
    const float ozoneExtinctionScale = constants.hasStratosphericOzone
        ? (constants.unpacked.stratosphericOzoneColumnScale * evaluateStratosphericOzoneDensityPerMeter(
               altitudeMeters, constants.unpacked.stratosphericOzoneCenterAltitudeMeters,
               constants.unpacked.stratosphericOzoneHalfWidthMeters
           ))
        : 0.0;
    const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * midpointMeters;
    const float inverseRadius = 1.0 / max(radiusMeters, 1.0);
    const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseRadius;
    const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

    AtmosphericSunColumns solarColumns;
    solarColumns.rayleighColumn = 0.0;
    solarColumns.mieColumn = 0.0;
    solarColumns.fogOpticalDepth = 0.0;
    solarColumns.stratosphericOzoneColumn = 0.0;
    solarColumns.visibleSolarFraction = 0.0;
    float sampleSolarZenith = 0.0;
    float multiScatterScale = 0.0;
    float thinFogFillScale = 0.0;
    float twilightOzoneSlantColumn = 0.0;
    float3 tintWarmthRgb = float3(1.0, 1.0, 1.0);
    if (constants.hasSolarContribution) {
        solarColumns = integrateAtmosphericSunColumns(
            samplePosition, radiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
            constants.solarAngularRadiusRadians, constants.planetRadiusMeters, constants.atmosphereRadiusMeters,
            constants.safeScaleHeightMeters, constants.unpacked.mieScaleHeightRatio, constants.includeMieColumn, true,
            constants.unpacked.groundFogExtinctionPerMeter, constants.unpacked.groundFogScaleHeightMeters,
            constants.unpacked.stratosphericOzoneColumnScale, constants.unpacked.stratosphericOzoneCenterAltitudeMeters,
            constants.unpacked.stratosphericOzoneHalfWidthMeters
        );
        sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseRadius;
        const float sampleRadiusRatio = min(constants.planetRadiusMeters * inverseRadius, 1.0);
        const float sampleHorizonCosine = -sqrt(max(0.0, 1.0 - sampleRadiusRatio * sampleRadiusRatio));
        const float diffuseSolarVisibility = evaluateTwilightDiffuseSolarVisibility(
            sampleSolarZenith, sampleHorizonCosine, solarColumns.visibleSolarFraction,
            constants.planetRadiusMeters * constants.inverseScaleHeight, constants.unpacked.multiScatterWeight, 1.0
        );
        twilightOzoneSlantColumn = evaluateTwilightMultiScatterOzoneSlantColumn(
            sampleSolarZenith, constants.unpacked.stratosphericOzoneColumnScale
        );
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
    const float4 shortRayleighExtinction =
        spectralRayleighCrossSectionShort * (constants.unpacked.rayleighOpticalDepth550 * rayleighScale);
    const float4 shortMieExtinction = constants.shortMieBands * mieScale;
    const float4 shortExtinction = shortRayleighExtinction + constants.shortMieAndAbsorptionBands * mieScale +
        spectralChappuisOzoneOpticalDepthShort * ozoneExtinctionScale +
        float4(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
    const float4 shortSource = evaluateFourBandSampleSource(
        spectralRayleighCrossSectionShort, spectralChappuisOzoneOpticalDepthShort,
        constants.unpacked.rayleighOpticalDepth550, constants.shortMieBands, constants.shortAbsorptionBands,
        constants.shortMieAndAbsorptionBands, interpolateRgbToShortBands(tintWarmthRgb), constants.shortGroundFogAlbedo,
        constants.shortLowerThermal, shortRayleighExtinction, shortMieExtinction, shortExtinction,
        constants.unpacked.groundFogVerticalOpticalDepth, constants.unpacked.mieAsymmetry,
        constants.unpacked.multiScatterWeight, rayleighDensity, mieDensity, fogDensity, fogExtinctionSample,
        constants.hasLocalGroundFog, constants.hasSolarContribution, solarColumns, constants.solarLuminosityScale,
        sampleSolarZenith, constants.rayleighPhase, constants.miePhase, constants.fogForwardPhase, multiScatterScale,
        thinFogFillScale, constants.hasThermalUnderglow, thermalScale, twilightOzoneSlantColumn
    );

    const float4 longRayleighExtinction =
        spectralRayleighCrossSectionLong * (constants.unpacked.rayleighOpticalDepth550 * rayleighScale);
    const float4 longMieExtinction = constants.longMieBands * mieScale;
    const float4 longExtinction = longRayleighExtinction + constants.longMieAndAbsorptionBands * mieScale +
        spectralChappuisOzoneOpticalDepthLong * ozoneExtinctionScale +
        float4(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
    const float4 longSource = evaluateFourBandSampleSource(
        spectralRayleighCrossSectionLong, spectralChappuisOzoneOpticalDepthLong,
        constants.unpacked.rayleighOpticalDepth550, constants.longMieBands, constants.longAbsorptionBands,
        constants.longMieAndAbsorptionBands, interpolateRgbToLongBands(tintWarmthRgb), constants.longGroundFogAlbedo,
        constants.longLowerThermal, longRayleighExtinction, longMieExtinction, longExtinction,
        constants.unpacked.groundFogVerticalOpticalDepth, constants.unpacked.mieAsymmetry,
        constants.unpacked.multiScatterWeight, rayleighDensity, mieDensity, fogDensity, fogExtinctionSample,
        constants.hasLocalGroundFog, constants.hasSolarContribution, solarColumns, constants.solarLuminosityScale,
        sampleSolarZenith, constants.rayleighPhase, constants.miePhase, constants.fogForwardPhase, multiScatterScale,
        thinFogFillScale, constants.hasThermalUnderglow, thermalScale, twilightOzoneSlantColumn
    );

    accumulateFourBandStep(shortExtinction, shortSource, stepMeters, accumulatedShort, transmittanceShort);
    accumulateFourBandStep(longExtinction, longSource, stepMeters, accumulatedLong, transmittanceLong);
}
