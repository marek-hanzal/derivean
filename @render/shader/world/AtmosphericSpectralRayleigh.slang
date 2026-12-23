// Six-band full-visible-spectrum ([380, 780] nm) CIE 1931 / ISO 11664-2 D65 Rayleigh scattering and radiative-transfer
// primitives evaluated in two compact 3-band halves (short: 444.5, 494.6, 536.2 nm; long: 578.4, 615.5, 651.8 nm)
// to eliminate 3-channel RGB (680/550/440 nm) spectral aliasing while preserving native GPU threadgroup occupancy.
// References: Wyman, Sloan & Shirley (2013); ISO/CIE 11664-2:2022 (D65); Sneep & Ubachs (2005);
// Eddington (1916); Meador & Weaver (1980) (docs/credits.md).
#pragma once

// D65 x CIE-CMF bin-weighted molecular Rayleigh cross-section ratio <(550 nm / lambda)^4> per spectral band.
static const float3 spectralRayleighCrossSectionShort = float3(2.3727952, 1.5419811, 1.1121534);
static const float3 spectralRayleighCrossSectionLong = float3(0.8205599, 0.6398260, 0.5086232);

// D65-normalized CIE 1931 XYZ -> linear Rec.709 (sRGB) projection rows (exact sum == 1.0000000 per channel).
static const float3 spectralCieRec709RedShort = float3(0.0679897, -0.2586605, -0.2140284);
static const float3 spectralCieRec709RedLong = float3(0.5094248, 0.7111956, 0.1840788);
static const float3 spectralCieRec709GreenShort = float3(-0.0834015, 0.2540822, 0.5685123);
static const float3 spectralCieRec709GreenLong = float3(0.2922533, -0.0171128, -0.0143335);
static const float3 spectralCieRec709BlueShort = float3(0.8712185, 0.2426587, -0.0529896);
static const float3 spectralCieRec709BlueLong = float3(-0.0466504, -0.0122978, -0.0019394);

// Strictly non-negative Rec.709 transmittance weights (exact sum == 1.0000000 per channel) for attenuating arbitrary
// linear RGB surface/cloud radiance without negative cross-channel leakage.
static const float spectralPositiveTransmittanceRedBand0 = 0.0461671;
static const float3 spectralPositiveTransmittanceRedLong = float3(0.3459148, 0.4829231, 0.1249950);
static const float2 spectralPositiveTransmittanceGreenShort12 = float2(0.2279076, 0.5099460);
static const float spectralPositiveTransmittanceGreenBand3 = 0.2621464;
static const float2 spectralPositiveTransmittanceBlueShort01 = float2(0.7821495, 0.2178505);

float3 interpolateRgbToShortBands(float3 linearRgb) {
    static const float weightAt495 = (494.62 - 450.0) / 85.0;
    return float3(linearRgb.z, lerp(linearRgb.z, linearRgb.y, weightAt495), linearRgb.y);
}

float3 interpolateRgbToLongBands(float3 linearRgb) {
    static const float weightAt578 = (578.43 - 535.0) / 80.0;
    return float3(lerp(linearRgb.y, linearRgb.x, weightAt578), linearRgb.x, linearRgb.x);
}

float3 projectThreeShortBandsRadianceToRgb(float3 shortBands) {
    return float3(
        dot(shortBands, spectralCieRec709RedShort),
        dot(shortBands, spectralCieRec709GreenShort),
        dot(shortBands, spectralCieRec709BlueShort)
    );
}

float3 projectThreeLongBandsRadianceToRgb(float3 longBands) {
    return float3(
        dot(longBands, spectralCieRec709RedLong),
        dot(longBands, spectralCieRec709GreenLong),
        dot(longBands, spectralCieRec709BlueLong)
    );
}

float3 projectThreeShortTransmittanceToRgb(float3 shortTransmittance) {
    return float3(
        shortTransmittance.x * spectralPositiveTransmittanceRedBand0,
        dot(shortTransmittance.yz, spectralPositiveTransmittanceGreenShort12),
        dot(shortTransmittance.xy, spectralPositiveTransmittanceBlueShort01)
    );
}

float3 projectThreeLongTransmittanceToRgb(float3 longTransmittance) {
    return float3(
        dot(longTransmittance, spectralPositiveTransmittanceRedLong),
        longTransmittance.x * spectralPositiveTransmittanceGreenBand3,
        0.0
    );
}

float3 projectSpectralBandSixRadianceToRgb(float3 shortBands, float3 longBands) {
    return max(
        projectThreeShortBandsRadianceToRgb(shortBands) + projectThreeLongBandsRadianceToRgb(longBands),
        float3(0.0, 0.0, 0.0)
    );
}

float3 projectSpectralBandSixTransmittanceToRgb(float3 shortTransmittance, float3 longTransmittance) {
    return saturate(
        projectThreeShortTransmittanceToRgb(shortTransmittance) +
        projectThreeLongTransmittanceToRgb(longTransmittance)
    );
}

float3 evaluateThreeBandBeerLambertTransmittance(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float rayleighOpticalDepth550,
    float3 rayleighCrossSection, float3 physicalMieAndAbsorptionBands
) {
    return exp(-(
        rayleighCrossSection * (rayleighOpticalDepth550 * rayleighColumn) +
        physicalMieAndAbsorptionBands * mieColumn +
        float3(fogOpticalDepth, fogOpticalDepth, fogOpticalDepth)
    ));
}

float3 evaluateSpectralSolarTransmittanceRgb(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float rayleighOpticalDepth550,
    float3 physicalMieAndAbsorptionRgb
) {
    const float safeRayleigh = max(rayleighOpticalDepth550, 0.0);
    const float3 shortTransmittance = evaluateThreeBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeRayleigh, spectralRayleighCrossSectionShort,
        interpolateRgbToShortBands(physicalMieAndAbsorptionRgb)
    );
    const float3 longTransmittance = evaluateThreeBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeRayleigh, spectralRayleighCrossSectionLong,
        interpolateRgbToLongBands(physicalMieAndAbsorptionRgb)
    );
    return saturate(projectSpectralBandSixRadianceToRgb(shortTransmittance, longTransmittance));
}

float3 evaluateSpectralPositiveTransmittanceRgb(
    float rayleighColumn, float mieColumn, float fogOpticalDepth, float rayleighOpticalDepth550,
    float3 physicalMieAndAbsorptionRgb
) {
    const float safeRayleigh = max(rayleighOpticalDepth550, 0.0);
    const float3 shortTransmittance = evaluateThreeBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeRayleigh, spectralRayleighCrossSectionShort,
        interpolateRgbToShortBands(physicalMieAndAbsorptionRgb)
    );
    const float3 longTransmittance = evaluateThreeBandBeerLambertTransmittance(
        rayleighColumn, mieColumn, fogOpticalDepth, safeRayleigh, spectralRayleighCrossSectionLong,
        interpolateRgbToLongBands(physicalMieAndAbsorptionRgb)
    );
    return projectSpectralBandSixTransmittanceToRgb(shortTransmittance, longTransmittance);
}

float3 evaluateThreeBandTopDownPenetration(
    float3 transportAbove, float multiScatterWeight, float effectiveSolarZenithCosine
) {
    const float eddingtonNumerator = 1.0 + 1.5 * saturate(effectiveSolarZenithCosine);
    const float3 eddington = min(
        float3(1.0, 1.0, 1.0),
        eddingtonNumerator / (float3(1.0, 1.0, 1.0) + 0.75 * max(transportAbove, float3(0.0)))
    );
    return lerp(float3(1.0, 1.0, 1.0), eddington, saturate(multiScatterWeight));
}
