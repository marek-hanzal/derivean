// Eight-band [380, 740] nm CIE 1931 / ISO 11664-2 D65 Rayleigh, Mie, and stratospheric Chappuis ozone spectral
// radiative-transfer primitives evaluated in two native float4 SIMD halves (short: 420.9, 450.5, 484.1, 524.6 nm;
// long: 558.2, 591.8, 625.5, 663.4 nm) and projected through CIE XYZ -> linear Rec.2020 -> gamut-safe linear Rec.709.
// References: Wyman, Sloan & Shirley (2013); ISO/CIE 11664-2:2022; ITU-R BT.2087; Sneep & Ubachs (2005);
// Burkholder & Talukdar (1994); Serdyuchenko et al. (2014); Eddington (1916); Meador & Weaver (1980) (docs/credits.md).
#pragma once

// D65 x CIE-CMF bin-weighted molecular Rayleigh cross-section ratio <(550 nm / lambda)^4> across 8 visible bands.
static const float4 spectralRayleighCrossSectionShort = float4(2.9268527, 2.2351398, 1.6736996, 1.2124483);
static const float4 spectralRayleighCrossSectionLong = float4(0.9456675, 0.7479757, 0.5993478, 0.4739475);

// Stratospheric Chappuis ozone 300 DU vertical optical depth (Burkholder & Talukdar 1994; Serdyuchenko et al. 2014).
static const float4 spectralChappuisOzoneOpticalDepthShort = float4(0.0004550, 0.0020715, 0.0067127, 0.0172982);
static const float4 spectralChappuisOzoneOpticalDepthLong = float4(0.0316036, 0.0386800, 0.0302999, 0.0154193);

// D65-normalized CIE 1931 XYZ -> linear Rec.2020 projection rows (exact sum == 1.0000000 per channel).
static const float4 spectralCieRec2020RedShort = float4(0.0138667, 0.0387994, -0.0441709, -0.0340119);
static const float4 spectralCieRec2020RedLong = float4(0.2029683, 0.4402210, 0.3315605, 0.0507669);
static const float4 spectralCieRec2020GreenShort = float4(-0.0146191, -0.0473305, 0.1120987, 0.3883077);
static const float4 spectralCieRec2020GreenLong = float4(0.4019754, 0.1535076, 0.0049693, 0.0010909);
static const float4 spectralCieRec2020BlueShort = float4(0.1267471, 0.6538020, 0.2138907, 0.0183363);
static const float4 spectralCieRec2020BlueLong = float4(-0.0086038, -0.0040122, -0.0001311, -0.0000289);

// Strictly non-negative Rec.709 transmittance weights (exact sum == 1.0000000 per channel) for attenuating arbitrary
// linear RGB surface/cloud/seabed radiance without negative cross-channel leakage.
static const float4 spectralPositiveTransmittanceRedShort = float4(0.0155350, 0.0309620, 0.0, 0.0);
static const float4 spectralPositiveTransmittanceRedLong = float4(0.0704030, 0.4449392, 0.3800965, 0.0580643);
static const float4 spectralPositiveTransmittanceGreenShort = float4(0.0, 0.0, 0.1162909, 0.3950109);
static const float4 spectralPositiveTransmittanceGreenLong = float4(0.3827274, 0.1059709, 0.0, 0.0);
static const float4 spectralPositiveTransmittanceBlueShort = float4(0.1291547, 0.6642071, 0.2066382, 0.0);

float4 interpolateRgbToShortBands(float3 linearRgb) {
    static const float weightAt484 = (484.0645 - 450.0) / 85.0;
    static const float weightAt525 = (524.6120 - 450.0) / 85.0;
    return float4(
        linearRgb.z,
        linearRgb.z,
        lerp(linearRgb.z, linearRgb.y, weightAt484),
        lerp(linearRgb.z, linearRgb.y, weightAt525)
    );
}

float4 interpolateRgbToLongBands(float3 linearRgb) {
    static const float weightAt558 = (558.1856 - 535.0) / 90.0;
    static const float weightAt592 = (591.8381 - 535.0) / 90.0;
    return float4(
        lerp(linearRgb.y, linearRgb.x, weightAt558),
        lerp(linearRgb.y, linearRgb.x, weightAt592),
        linearRgb.x,
        linearRgb.x
    );
}

// Converts linear Rec.2020 to gamut-safe linear Rec.709 (ITU-R BT.2087) via constant-luminance hue-preserving pull
// whenever a wide-gamut spectral radiance falls outside the Rec.709 triangle (preventing neon channel clipping).
float3 convertLinearRec2020ToGamutSafeRec709(float3 linearRec2020) {
    float3 linearRec709 = float3(
        1.6604910 * linearRec2020.x - 0.5876411 * linearRec2020.y - 0.0728499 * linearRec2020.z,
        -0.1245505 * linearRec2020.x + 1.1328999 * linearRec2020.y - 0.0083494 * linearRec2020.z,
        -0.0181508 * linearRec2020.x - 0.1005789 * linearRec2020.y + 1.1187297 * linearRec2020.z
    );
    const float luminanceY = max(0.0, 0.2126 * linearRec709.x + 0.7152 * linearRec709.y + 0.0722 * linearRec709.z);
    const float minimumChannel = min(linearRec709.x, min(linearRec709.y, linearRec709.z));
    if (minimumChannel < 0.0 && luminanceY > 1.0e-12) {
        const float compressionScale = luminanceY / (luminanceY - minimumChannel);
        linearRec709 = float3(luminanceY, luminanceY, luminanceY) +
            compressionScale * (linearRec709 - float3(luminanceY, luminanceY, luminanceY));
    }
    return max(linearRec709, float3(0.0, 0.0, 0.0));
}

float3 projectSpectralBandEightRadianceToRgb(float4 shortBands, float4 longBands) {
    const float3 linearRec2020 = float3(
        dot(shortBands, spectralCieRec2020RedShort) + dot(longBands, spectralCieRec2020RedLong),
        dot(shortBands, spectralCieRec2020GreenShort) + dot(longBands, spectralCieRec2020GreenLong),
        dot(shortBands, spectralCieRec2020BlueShort) + dot(longBands, spectralCieRec2020BlueLong)
    );
    return convertLinearRec2020ToGamutSafeRec709(linearRec2020);
}

float3 projectSpectralBandEightTransmittanceToRgb(float4 shortTransmittance, float4 longTransmittance) {
    return saturate(float3(
        dot(shortTransmittance, spectralPositiveTransmittanceRedShort) +
            dot(longTransmittance, spectralPositiveTransmittanceRedLong),
        dot(shortTransmittance, spectralPositiveTransmittanceGreenShort) +
            dot(longTransmittance, spectralPositiveTransmittanceGreenLong),
        dot(shortTransmittance, spectralPositiveTransmittanceBlueShort)
    ));
}

float4 evaluateFourBandBeerLambertTransmittance(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float stratosphericOzoneColumn,
    float rayleighOpticalDepth550, float4 rayleighCrossSection, float4 physicalMieAndAbsorptionBands,
    float4 chappuisOzoneCrossSection
) {
    return exp(-(
        rayleighCrossSection * (rayleighOpticalDepth550 * rayleighColumn) +
        physicalMieAndAbsorptionBands * mieColumn +
        chappuisOzoneCrossSection * stratosphericOzoneColumn +
        float4(fogOpticalDepth, fogOpticalDepth, fogOpticalDepth, fogOpticalDepth)
    ));
}

float3 evaluateSpectralSolarTransmittanceRgb(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float rayleighOpticalDepth550,
    float3 physicalMieAndAbsorptionRgb, float stratosphericOzoneColumn = 0.0
) {
    const float safeRayleigh = max(rayleighOpticalDepth550, 0.0);
    const float safeOzone = max(stratosphericOzoneColumn, 0.0);
    const float4 shortTransmittance = evaluateFourBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeOzone, safeRayleigh, spectralRayleighCrossSectionShort,
        interpolateRgbToShortBands(physicalMieAndAbsorptionRgb), spectralChappuisOzoneOpticalDepthShort
    );
    const float4 longTransmittance = evaluateFourBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeOzone, safeRayleigh, spectralRayleighCrossSectionLong,
        interpolateRgbToLongBands(physicalMieAndAbsorptionRgb), spectralChappuisOzoneOpticalDepthLong
    );
    return saturate(projectSpectralBandEightRadianceToRgb(shortTransmittance, longTransmittance));
}

float3 evaluateSpectralPositiveTransmittanceRgb(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float rayleighOpticalDepth550,
    float3 physicalMieAndAbsorptionRgb, float stratosphericOzoneColumn = 0.0
) {
    const float safeRayleigh = max(rayleighOpticalDepth550, 0.0);
    const float safeOzone = max(stratosphericOzoneColumn, 0.0);
    const float4 shortTransmittance = evaluateFourBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeOzone, safeRayleigh, spectralRayleighCrossSectionShort,
        interpolateRgbToShortBands(physicalMieAndAbsorptionRgb), spectralChappuisOzoneOpticalDepthShort
    );
    const float4 longTransmittance = evaluateFourBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeOzone, safeRayleigh, spectralRayleighCrossSectionLong,
        interpolateRgbToLongBands(physicalMieAndAbsorptionRgb), spectralChappuisOzoneOpticalDepthLong
    );
    return projectSpectralBandEightTransmittanceToRgb(shortTransmittance, longTransmittance);
}

float4 evaluateFourBandTopDownPenetration(
    float4 transportAbove, float multiScatterWeight, float effectiveSolarZenithCosine
) {
    const float eddingtonNumerator = 1.0 + 1.5 * saturate(effectiveSolarZenithCosine);
    const float4 eddington = min(
        float4(1.0, 1.0, 1.0, 1.0),
        eddingtonNumerator / (float4(1.0, 1.0, 1.0, 1.0) + 0.75 * max(transportAbove, float4(0.0, 0.0, 0.0, 0.0)))
    );
    return lerp(float4(1.0, 1.0, 1.0, 1.0), eddington, saturate(multiScatterWeight));
}
