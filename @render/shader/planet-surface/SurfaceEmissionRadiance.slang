// Per-pixel physical Planck blackbody thermal emission with optional legacy uniform ambient-skin gating.
// Moving blackbody evaluation from vertex Gouraud interpolation into fragment shading eliminates triangular
// sawtooth artifacts across sharp incandescent thermal fronts (Planck 1901; Wyman, Sloan & Shirley 2013; docs/credits.md).
#pragma once

#include "world/PhysicalBlackbodyCommon.slang"

float3 resolveSurfaceEmissionRadiance(float surfaceTemperatureKelvin, float4 ambientMoltenSkinParameters) {
    float effectiveTemperatureKelvin = surfaceTemperatureKelvin;
    if (ambientMoltenSkinParameters.x > 0.0 && ambientMoltenSkinParameters.y > 0.0 &&
        ambientMoltenSkinParameters.w > ambientMoltenSkinParameters.z &&
        effectiveTemperatureKelvin > ambientMoltenSkinParameters.z) {
        const float referenceTemperatureKelvin = ambientMoltenSkinParameters.x;
        const float meltGateStartKelvin = ambientMoltenSkinParameters.z;
        const float meltGateEndKelvin = ambientMoltenSkinParameters.w;
        const float meltWeight = smoothstep(meltGateStartKelvin, max(meltGateEndKelvin, meltGateStartKelvin + 1.0),
                                            effectiveTemperatureKelvin);
        // Release fresh shock-heated impact craters well above the ambient ocean reference so legacy uniform cooling
        // never crushes incandescent bolide melt sheets.
        const float superheatRelease =
            1.0 - smoothstep(referenceTemperatureKelvin + 120.0, referenceTemperatureKelvin + 280.0,
                             effectiveTemperatureKelvin);
        const float skinScale = min(1.0, ambientMoltenSkinParameters.y / referenceTemperatureKelvin);
        const float cooledTargetKelvin = effectiveTemperatureKelvin > referenceTemperatureKelvin
            ? (effectiveTemperatureKelvin * skinScale)
            : min(effectiveTemperatureKelvin, ambientMoltenSkinParameters.y);
        effectiveTemperatureKelvin = lerp(effectiveTemperatureKelvin, cooledTargetKelvin, meltWeight * superheatRelease);
    }
    return effectiveTemperatureKelvin > kBlackbodyVisibilityStartKelvin
        ? (computePhysicalBlackbodyLinearColor(effectiveTemperatureKelvin) * referenceSilicateThermalEmissivity)
        : float3(0.0, 0.0, 0.0);
}
