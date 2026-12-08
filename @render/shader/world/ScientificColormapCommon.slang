#pragma once
// Perceptually uniform scientific colormaps for GPU-only Orbital Diagnostic Map Overlays (#97).
// References:
//   - van der Walt, S., & Smith, N. (2015). mpl colormaps (viridis, inferno, plasma). SciPy 2015.
//   - Crameri, F., Shephard, G. E., & Heron, P. J. (2020). The misuse of colour in science communication.
//     Nature Communications, 11, 5444 (batlow).
//   - Crameri, F. (2026). Scientific colour maps, version 9.0.0 (vik). See docs/credits.md.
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

static const uint geothermalFluxOverlayMode = 5u;

float3 evaluateSignedGeothermalFluxLinearRgb(float heatFluxWattsPerSquareMeter) {
    // Nine evenly spaced samples from Crameri's vik palette. Zero is the midpoint.
    static const float3 colorStops[9] = {
        float3(0.0088, 0.0376, 0.1528),
        float3(0.1724, 0.2867, 0.4068),
        float3(0.3163, 0.5041, 0.6252),
        float3(0.6183, 0.7325, 0.8024),
        float3(0.9664, 0.9608, 0.9587),
        float3(0.8246, 0.6922, 0.6257),
        float3(0.6614, 0.4415, 0.3374),
        float3(0.4216, 0.2382, 0.1916),
        float3(0.1529, 0.0138, 0.0319),
    };
    // Retain the previous visual scale limits as the logarithmic knee and endpoint. The knee
    // resolves weak flux around zero; logarithmic compression above it leaves room for strong flux.
    static const float kneeWattsPerSquareMeter = 0.01;
    static const float limitWattsPerSquareMeter = 100000.0;
    const float magnitudeWattsPerSquareMeter = min(abs(heatFluxWattsPerSquareMeter), limitWattsPerSquareMeter);
    const float normalizedMagnitude = log(1.0 + magnitudeWattsPerSquareMeter / kneeWattsPerSquareMeter) /
        log(1.0 + limitWattsPerSquareMeter / kneeWattsPerSquareMeter);
    const float palettePosition = 4.0 + 4.0 * sign(heatFluxWattsPerSquareMeter) * normalizedMagnitude;
    const uint lowerStop = min(uint(floor(palettePosition)), 7u);
    return convertScientificSrgbToLinear(lerp(
        colorStops[lowerStop], colorStops[lowerStop + 1u], palettePosition - float(lowerStop)
    ));
}

// Evaluates the calibrated linear-RGB scientific colormap for active Slice 4.4 modes (1..5)
// or a clean neutral zero-field slate baseline for reserved Slice 5 modes (6..9).
// The crust age and geothermal overlays receive physical values after rasterization.
float3 evaluateOrbitalDiagnosticOverlayLinearRgb(
    uint overlayModeIndex, float diagnosticValue, float inverseLogCrustAgeScale
) {
    if (overlayModeIndex == 1u) {
        return evaluateBatlowLinearRgb(diagnosticValue);
    }
    if (overlayModeIndex == 2u) {
        return evaluateInfernoLinearRgb(diagnosticValue);
    }
    if (overlayModeIndex == 3u) {
        return evaluateViridisLinearRgb(diagnosticValue);
    }
    if (overlayModeIndex == 4u) {
        const float crustAgeYears = max(0.0, diagnosticValue);
        const float normalizedAge = log(1.0 + crustAgeYears) * inverseLogCrustAgeScale;
        return evaluatePlasmaLinearRgb(normalizedAge);
    }
    if (overlayModeIndex == geothermalFluxOverlayMode) {
        return evaluateSignedGeothermalFluxLinearRgb(diagnosticValue);
    }
    // Reserved Slice 5 slots (LithosphericStress, PlateVelocity, PlasticStrain, FaultDamage):
    // clean neutral zero-field baseline with zero synthetic procedural noise.
    return convertScientificSrgbToLinear(float3(0.22, 0.27, 0.33));
}
