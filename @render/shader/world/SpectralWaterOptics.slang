// Data-driven 8-band [380, 740] nm dielectric fluid absorption, Beer-Lambert transmittance, and Gordon et al. (1988) /
// Mobley (1994) / Lee et al. (2002) water-leaving volume reflectance projected via CIE XYZ -> Rec.2020 -> Rec.709.
// Pure liquid water anchors follow Pope & Fry (1997) Table 3 and Morel (1974) / Smith & Baker (1981), smoothly
// modulated by per-vertex fluid optical absorption with zero hardcoded per-material shader branches.
// References: Pope & Fry (1997); Morel (1974); Smith & Baker (1981); Gordon et al. (1988); Mobley (1994);
// Lee, Carder & Arnone (2002); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "world/AtmosphericSpectralRayleigh.slang"

// Reference visible-spectrum liquid water absorption anchors [m^-1] at (625, 535, 450) nm matching vertex defaults.
static const float3 referenceDielectricFluidAbsorptionRgb = float3(0.340, 0.0434, 0.00635);

// Pope & Fry (1997) Table 3 pure liquid water absorption a_w(lambda) [m^-1] across the 8 CIE-core bands [380, 740] nm.
static const float4 spectralPureFluidAbsorptionShort = float4(0.004815, 0.008373, 0.014490, 0.040854);
static const float4 spectralPureFluidAbsorptionLong = float4(0.061697, 0.160486, 0.287093, 0.414451);

// Morel (1974) / Smith & Baker (1981) pure water molecular backscattering b_bw(lambda) = 0.00144 * (500/lambda)^4.32 [m^-1].
static const float4 spectralPureFluidBackscatterShort = float4(0.0030435, 0.0022750, 0.0016643, 0.0011749);
static const float4 spectralPureFluidBackscatterLong = float4(0.0008983, 0.0006973, 0.0005489, 0.0004260);

// Mobley (1994) exponential dissolved-organic absorption shape exp(-0.014 * (lambda - 440 nm)) across 8 bands.
static const float4 spectralDissolvedOrganicShapeShort = float4(1.307009, 0.863533, 0.539613, 0.305878);
static const float4 spectralDissolvedOrganicShapeLong = float4(0.191169, 0.119345, 0.074447, 0.043836);

// Coastal mineral / biogenic particulate backscatter spectral slope (550 nm / lambda)^0.5 across 8 bands.
static const float4 spectralParticulateSlopeShort = float4(1.143153, 1.104952, 1.065933, 1.023911);
static const float4 spectralParticulateSlopeLong = float4(0.992641, 0.964006, 0.937672, 0.910544);

struct SpectralFluidColumnOptics {
    float3 twoWayTransmittanceRgb;
    float3 volumeScatterAlbedoRgb;
};

void computeDataDrivenFluidAbsorptionBands(
    float3 absorptionCoefficientPerMeter, float scaleMultiplier,
    out float4 absorptionShortOut, out float4 absorptionLongOut
) {
    const float3 safeAbsorption = max(absorptionCoefficientPerMeter, float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 spectralRatioRgb = safeAbsorption / referenceDielectricFluidAbsorptionRgb;
    absorptionShortOut =
        spectralPureFluidAbsorptionShort * interpolateRgbToShortBands(spectralRatioRgb) * scaleMultiplier;
    absorptionLongOut =
        spectralPureFluidAbsorptionLong * interpolateRgbToLongBands(spectralRatioRgb) * scaleMultiplier;
}

float3 evaluateSpectralFluidTransmittanceRgb(float3 absorptionCoefficientPerMeter, float opticalPathMeters) {
    const float clampedPathMeters = clamp(opticalPathMeters, 0.0, 2.0e4);
    float4 absorptionShort;
    float4 absorptionLong;
    computeDataDrivenFluidAbsorptionBands(absorptionCoefficientPerMeter, 1.0, absorptionShort, absorptionLong);
    return projectSpectralBandEightTransmittanceToRgb(
        exp(-absorptionShort * clampedPathMeters), exp(-absorptionLong * clampedPathMeters)
    );
}

// Evaluates 8-band two-way Beer-Lambert transmittance and Gordon et al. (1988) / Mobley (1994) water-leaving volume
// reflectance across shallow coastal shelves (turquoise), intermediate continental margins (cerulean), abyssal basins
// (deep sapphire), and suspended-sediment estuary plumes.
SpectralFluidColumnOptics evaluateSpectralFluidColumnOptics(
    float3 absorptionCoefficientPerMeter, float absorptionScaleMultiplier, float totalOpticalPathMeters,
    float volumeScatterDepthMeters, float turbidityLoad, float channelFlowRegimeWeight
) {
    const float clampedPathMeters = clamp(totalOpticalPathMeters, 0.0, 2.0e4);
    const float depthTransition = 1.0 - exp(-max(volumeScatterDepthMeters, 0.0) / 35.0);

    float4 baseAbsorptionShort;
    float4 baseAbsorptionLong;
    computeDataDrivenFluidAbsorptionBands(absorptionCoefficientPerMeter, 1.0, baseAbsorptionShort, baseAbsorptionLong);

    // Smooth optical clarity scaling ensures strongly absorbing non-water fluids are not forced into Case-1 water CDOM.
    const float blueAbsorptionRatio =
        max(absorptionCoefficientPerMeter.z, 1.0e-4) / referenceDielectricFluidAbsorptionRgb.z;
    const float clearDielectricWeight = saturate(1.0 / (1.0 + 0.35 * max(blueAbsorptionRatio - 1.0, 0.0)));

    // Trace Case-1 dissolved organics (Mobley 1994): slightly elevated on shallow shelves (0.028 m^-1 at 440 nm),
    // tapering to oligotrophic open-ocean values (0.010 m^-1) in deep basins.
    const float dissolvedOrganicAt440 = lerp(0.028, 0.010, depthTransition) * clearDielectricWeight;
    const float4 totalAbsorptionShort =
        baseAbsorptionShort * absorptionScaleMultiplier + spectralDissolvedOrganicShapeShort * dissolvedOrganicAt440;
    const float4 totalAbsorptionLong =
        baseAbsorptionLong * absorptionScaleMultiplier + spectralDissolvedOrganicShapeLong * dissolvedOrganicAt440;

    // Pure molecular backscatter (Morel 1974) + mild shallow shelf mineral/biogenic scatter + estuary sediment plumes.
    const float shelfParticulateAt550 = lerp(0.0028, 0.00025, depthTransition) * clearDielectricWeight;
    const float3 sedimentBackscatterRgb =
        float3(0.26, 0.25, 0.17) * turbidityLoad + float3(0.036, 0.036, 0.036) * channelFlowRegimeWeight;
    const float4 totalBackscatterShort =
        spectralPureFluidBackscatterShort * clearDielectricWeight +
        spectralParticulateSlopeShort * shelfParticulateAt550 +
        interpolateRgbToShortBands(sedimentBackscatterRgb);
    const float4 totalBackscatterLong =
        spectralPureFluidBackscatterLong * clearDielectricWeight +
        spectralParticulateSlopeLong * shelfParticulateAt550 +
        interpolateRgbToLongBands(sedimentBackscatterRgb);

    const float4 albedoRatioShort = totalBackscatterShort /
        max(baseAbsorptionShort + spectralDissolvedOrganicShapeShort * dissolvedOrganicAt440 + totalBackscatterShort,
            float4(1.0e-4, 1.0e-4, 1.0e-4, 1.0e-4));
    const float4 albedoRatioLong = totalBackscatterLong /
        max(baseAbsorptionLong + spectralDissolvedOrganicShapeLong * dissolvedOrganicAt440 + totalBackscatterLong,
            float4(1.0e-4, 1.0e-4, 1.0e-4, 1.0e-4));

    // Gordon et al. (1988) / Mobley (1994) Eq. 4.18 / Lee et al. (2002) water-leaving irradiance reflectance factor:
    // pi * (t_wu / n_w^2) * (0.089 * u + 0.125 * u^2) ~ 0.165 * u + 0.220 * u^2.
    const float4 volumeReflectanceShort = albedoRatioShort * (0.165 + 0.220 * albedoRatioShort);
    const float4 volumeReflectanceLong = albedoRatioLong * (0.165 + 0.220 * albedoRatioLong);

    SpectralFluidColumnOptics result;
    result.twoWayTransmittanceRgb = projectSpectralBandEightTransmittanceToRgb(
        exp(-totalAbsorptionShort * clampedPathMeters), exp(-totalAbsorptionLong * clampedPathMeters)
    );
    result.volumeScatterAlbedoRgb =
        projectSpectralBandEightRadianceToRgb(volumeReflectanceShort, volumeReflectanceLong);
    return result;
}
