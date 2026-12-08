#pragma once

float computeEffectiveBoundaryLayerThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float mantleTemperatureKelvin
) {
    const float baseThickness = max(crustParameters.y, 1.0);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float thinningSensitivity = plumeParameters.z;
    if (!enablePlumes || thinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const float referenceTemperatureKelvin = twoLayerParameters.y;
    const float anomalyKelvin = mantleTemperatureKelvin - referenceTemperatureKelvin;
    const float exponent = clamp(-thinningSensitivity * (anomalyKelvin / 500.0), -3.5, 2.0);
    return clamp(baseThickness * exp(exponent), 1.0, baseThickness * 8.0);
}

float computePlumeHeatPipeConductanceGpu(
    float4 convectionParameters,
    float4 plumeParameters,
    float mantleTemperatureKelvin,
    float crustThicknessMeters
) {
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float referenceConductance = plumeParameters.y;
    if (!enablePlumes || referenceConductance <= 0.0) {
        return 0.0;
    }
    const float excessAboveThreshold = mantleTemperatureKelvin - plumeParameters.x;
    if (excessAboveThreshold <= 0.0) {
        return 0.0;
    }
    const float normalizedThickness = max(0.0, crustThicknessMeters) / 500.0;
    const float lithosphereTransmission = 1.0 / (1.0 + normalizedThickness * normalizedThickness);
    const float normalizedExcess = excessAboveThreshold / 150.0;
    return referenceConductance * normalizedExcess * normalizedExcess * lithosphereTransmission;
}
