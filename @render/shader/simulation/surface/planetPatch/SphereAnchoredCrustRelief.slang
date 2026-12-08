#pragma once

#include "simulation/math/AccurateSinc.slang"

// Evaluates the exact sphere-anchored volcanic crust relief [m] matching BuildSurfaceCrustReliefParams.cpp (#108).
float evaluateGlobalCrustReliefCommon(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float4 waveVectorAndPhase[8],
    float4 amplitudes03,
    float4 amplitudes47
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float angularDistanceRadians = distanceMeters / radius;
    const float sincValue = computeAccurateSincGpu(angularDistanceRadians);
    const float halfAngleRadians = 0.5 * angularDistanceRadians;
    const float halfSine = halfAngleRadians * computeAccurateSincGpu(halfAngleRadians);
    const float deltaEastMeters = localEastMeters * sincValue;
    const float deltaNorthMeters = localNorthMeters * sincValue;
    const float deltaUpMeters = -2.0 * radius * halfSine * halfSine;

    float reliefMeters = 0.0;
    [unroll]
    for (uint modeIndex = 0u; modeIndex < 4u; ++modeIndex) {
        const float amplitude = amplitudes03[modeIndex];
        if (amplitude > 0.0) {
            const float4 waveVector = waveVectorAndPhase[modeIndex];
            reliefMeters += amplitude * sin(
                waveVector.w + waveVector.x * deltaEastMeters + waveVector.y * deltaNorthMeters + waveVector.z * deltaUpMeters
            );
        }
    }
    [unroll]
    for (uint modeIndex = 0u; modeIndex < 4u; ++modeIndex) {
        const float amplitude = amplitudes47[modeIndex];
        if (amplitude > 0.0) {
            const float4 waveVector = waveVectorAndPhase[modeIndex + 4u];
            reliefMeters += amplitude * sin(
                waveVector.w + waveVector.x * deltaEastMeters + waveVector.y * deltaNorthMeters + waveVector.z * deltaUpMeters
            );
        }
    }
    return reliefMeters;
}
