#pragma once
// Perceptually uniform scientific colormaps for GPU-only Orbital Diagnostic Map Overlays (#97).
// References:
//   - van der Walt, S., & Smith, N. (2015). mpl colormaps (viridis, inferno, plasma, magma). SciPy 2015.
//   - Crameri, F., Shephard, G. E., & Heron, P. J. (2020). The misuse of colour in science communication.
//     Nature Communications, 11, 5444 (batlow).
//   - IEC 61966-2-1 (1999) exact piecewise sRGB transfer function.

float3 convertScientificSrgbToLinear(float3 srgbColor) {
    const float3 clampedColor = saturate(srgbColor);
    const float3 lowSegment = clampedColor / 12.92;
    const float3 highSegment = pow((clampedColor + 0.055) / 1.055, float3(2.4, 2.4, 2.4));
    return select(clampedColor <= 0.04045, lowSegment, highSegment);
}

float3 sampleEightStopColormapSrgb(float normalizedValue, float3 colorStops[8]) {
    const float scaledPosition = clamp(normalizedValue, 0.0, 1.0) * 7.0;
    const uint lowerIndex = min(uint(floor(scaledPosition)), 6u);
    const float blendFraction = scaledPosition - float(lowerIndex);
    return lerp(colorStops[lowerIndex], colorStops[lowerIndex + 1u], blendFraction);
}

float3 evaluateBatlowLinearRgb(float normalizedValue) {
    static const float3 kBatlowSrgbStops[8] = {
        float3(0.005, 0.098, 0.349),
        float3(0.056, 0.226, 0.369),
        float3(0.159, 0.354, 0.365),
        float3(0.340, 0.461, 0.300),
        float3(0.580, 0.531, 0.242),
        float3(0.818, 0.588, 0.337),
        float3(0.961, 0.674, 0.569),
        float3(0.992, 0.800, 0.800),
    };
    return convertScientificSrgbToLinear(sampleEightStopColormapSrgb(normalizedValue, kBatlowSrgbStops));
}

float3 evaluateInfernoLinearRgb(float normalizedValue) {
    static const float3 kInfernoSrgbStops[8] = {
        float3(0.001, 0.000, 0.014),
        float3(0.157, 0.044, 0.326),
        float3(0.397, 0.082, 0.431),
        float3(0.623, 0.165, 0.388),
        float3(0.831, 0.282, 0.258),
        float3(0.961, 0.490, 0.082),
        float3(0.980, 0.745, 0.145),
        float3(0.988, 0.998, 0.645),
    };
    return convertScientificSrgbToLinear(sampleEightStopColormapSrgb(normalizedValue, kInfernoSrgbStops));
}

float3 evaluateViridisLinearRgb(float normalizedValue) {
    static const float3 kViridisSrgbStops[8] = {
        float3(0.267, 0.005, 0.329),
        float3(0.275, 0.195, 0.494),
        float3(0.212, 0.361, 0.553),
        float3(0.153, 0.498, 0.557),
        float3(0.122, 0.633, 0.530),
        float3(0.290, 0.757, 0.427),
        float3(0.627, 0.855, 0.224),
        float3(0.993, 0.906, 0.144),
    };
    return convertScientificSrgbToLinear(sampleEightStopColormapSrgb(normalizedValue, kViridisSrgbStops));
}

float3 evaluatePlasmaLinearRgb(float normalizedValue) {
    static const float3 kPlasmaSrgbStops[8] = {
        float3(0.050, 0.030, 0.528),
        float3(0.327, 0.008, 0.642),
        float3(0.546, 0.040, 0.648),
        float3(0.723, 0.197, 0.538),
        float3(0.859, 0.360, 0.408),
        float3(0.955, 0.533, 0.285),
        float3(0.994, 0.741, 0.169),
        float3(0.940, 0.975, 0.131),
    };
    return convertScientificSrgbToLinear(sampleEightStopColormapSrgb(normalizedValue, kPlasmaSrgbStops));
}

float3 evaluateMagmaLinearRgb(float normalizedValue) {
    static const float3 kMagmaSrgbStops[8] = {
        float3(0.001, 0.000, 0.014),
        float3(0.140, 0.068, 0.318),
        float3(0.354, 0.085, 0.494),
        float3(0.569, 0.169, 0.506),
        float3(0.780, 0.240, 0.451),
        float3(0.945, 0.376, 0.365),
        float3(0.995, 0.659, 0.451),
        float3(0.987, 0.991, 0.750),
    };
    return convertScientificSrgbToLinear(sampleEightStopColormapSrgb(normalizedValue, kMagmaSrgbStops));
}

// Evaluates the calibrated linear-RGB scientific colormap for active Slice 4.4 modes (1..5)
// or a clean neutral zero-field slate baseline for reserved Slice 5 modes (6..9).
float3 evaluateOrbitalDiagnosticOverlayLinearRgb(uint overlayModeIndex, float normalizedScalar) {
    if (overlayModeIndex == 1u) {
        return evaluateBatlowLinearRgb(normalizedScalar);
    }
    if (overlayModeIndex == 2u) {
        return evaluateInfernoLinearRgb(normalizedScalar);
    }
    if (overlayModeIndex == 3u) {
        return evaluateViridisLinearRgb(normalizedScalar);
    }
    if (overlayModeIndex == 4u) {
        return evaluatePlasmaLinearRgb(normalizedScalar);
    }
    if (overlayModeIndex == 5u) {
        return evaluateMagmaLinearRgb(normalizedScalar);
    }
    // Reserved Slice 5 slots (LithosphericStress, PlateVelocity, PlasticStrain, FaultDamage):
    // clean neutral zero-field baseline with zero synthetic procedural noise.
    return convertScientificSrgbToLinear(float3(0.22, 0.27, 0.33));
}
