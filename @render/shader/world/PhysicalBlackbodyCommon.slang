#pragma once
// Shared Planck (1901) + Wyman, Sloan & Shirley (2013) CIE 1931 380-780 nm 16-bin quadrature
// blackbody emission helper for ThermalGlobe.vert.slang (matching ComputeSurfaceEmissionRadiance.cpp).

static const float kBlackbodyReferenceLinearLuminanceAt1800K = 5.8013436e-5;
// Visual exposure choice [linear radiance units]: CIE Rec. 709 luminance at 1800 K calibrated for
// AgX 16.5 EV HDR headroom without pre-compression so incandescent terrain glows naturally.
static const float kBlackbodyExposureLuminanceAtReference = 1.78;
// Reference gray-body silicate crust and basaltic lava emissivity (matches ThermalGlobe and atmospheric underglow).
static const float referenceSilicateThermalEmissivity = 0.94;
// Smooth C1 visibility taper [K] strictly below the ~798 K physical Draper point (Draper 1847):
// at 650 K physical radiance is 1.07e-10 of 1800 K (< 10^-7 of an 8-bit sRGB step), eliminating
// any discontinuity around 700 K while short-circuiting cold terrain pixels below 550 K.
static const float kBlackbodyVisibilityStartKelvin = 550.0;
static const float kBlackbodyVisibilityFullKelvin = 650.0;

// Exact pre-evaluated 16-bin 25 nm midpoint quadrature over 380-780 nm of Wyman, Sloan & Shirley (2013)
// CIE 1931 2-degree standard observer matching functions folded with Planck's wavelength^-5 factor and
// CODATA 2018 c_2 = 1.43877688e7 nm*K:
//   row = float4(c_2 / wavelengthNanometers, cieX / wavelengthUm^5, cieY / wavelengthUm^5, cieZ / wavelengthUm^5).
static const float4 kBlackbodyCie1931SpectralWeights[16] = {
    float4(36656.7357,  0.3294709,  0.0763930,   2.8689831), // 392.5 nm
    float4(34461.7216,  8.8691979,  0.3596069,  39.6657970), // 417.5 nm
    float4(32514.7317, 21.2828236,  1.2979502, 103.7061776), // 442.5 nm
    float4(30775.9760,  9.6426892,  3.5916375,  63.2640952), // 467.5 nm
    float4(29213.7437,  0.7060517,  8.1825908,  14.0049797), // 492.5 nm
    float4(27802.4517,  1.4272762, 17.6757217,   2.6828207), // 517.5 nm
    float4(26521.2328,  6.7680012, 20.6112307,   0.3510853), // 542.5 nm
    float4(25352.8965, 12.4279528, 16.3689830,   0.0286710), // 567.5 nm
    float4(24283.1541, 14.1937033, 10.0207935,   0.0014585), // 592.5 nm
    float4(23300.0304,  9.9885495,  4.5009259,   0.0000462), // 617.5 nm
    float4(22393.4144,  3.7259443,  1.4342810,   0.0000009), // 642.5 nm
    float4(21554.7098,  0.7295826,  0.3174679,   0.0000000), // 667.5 nm
    float4(20776.5614,  0.0749508,  0.0484292,   0.0000000), // 692.5 nm
    float4(20052.6394,  0.0040376,  0.0050803,   0.0000000), // 717.5 nm
    float4(19377.4664,  0.0001140,  0.0003662,   0.0000000), // 742.5 nm
    float4(18746.2785,  0.0000017,  0.0000181,   0.0000000), // 767.5 nm
};

// Integrates Planck spectral radiance B_lambda(lambda, T) against Wyman-Sloan-Shirley (2013) CIE 1931
// matching functions over 380-780 nm (16-bin 25 nm midpoint quadrature) and converts CIE XYZ (D65) to
// linear sRGB (IEC 61966-2-1), normalized to kBlackbodyExposureLuminanceAtReference at 1800 K.
float3 computePhysicalBlackbodyLinearColor(float temperatureKelvin) {
    if (temperatureKelvin <= kBlackbodyVisibilityStartKelvin) {
        return float3(0.0, 0.0, 0.0);
    }
    const float visibilityTaper = smoothstep(
        kBlackbodyVisibilityStartKelvin, kBlackbodyVisibilityFullKelvin, temperatureKelvin
    );
    const float inverseTemperatureKelvin = 1.0 / temperatureKelvin;

    float3 tristimulusXyz = float3(0.0, 0.0, 0.0);
    [unroll]
    for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
        const float4 spectralRow = kBlackbodyCie1931SpectralWeights[sampleIndex];
        const float exponent = spectralRow.x * inverseTemperatureKelvin;
        if (exponent < 80.0) {
            tristimulusXyz += spectralRow.yzw / (exp(exponent) - 1.0);
        }
    }

    // Standard IEC 61966-2-1 CIE XYZ (D65) to linear sRGB matrix (matching BlackbodyRadiation.cpp).
    const float3 unscaledLinearRgb = max(
        float3(
            3.2406 * tristimulusXyz.x - 1.5372 * tristimulusXyz.y - 0.4986 * tristimulusXyz.z,
            -0.9689 * tristimulusXyz.x + 1.8758 * tristimulusXyz.y + 0.0415 * tristimulusXyz.z,
            0.0557 * tristimulusXyz.x - 0.2040 * tristimulusXyz.y + 1.0570 * tristimulusXyz.z
        ),
        float3(0.0, 0.0, 0.0)
    );
    const float exposureScale =
        (kBlackbodyExposureLuminanceAtReference / kBlackbodyReferenceLinearLuminanceAt1800K) * visibilityTaper;
    return unscaledLinearRgb * exposureScale;
}
