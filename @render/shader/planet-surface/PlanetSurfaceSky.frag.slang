#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("fragment")]
float4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float sunHeightAboveHorizonRadians = evaluateSunHeightAbovePlanetLimbRadians(
        uniforms.observerPositionMeters.xyz,
        uniforms.atmosphericShellParameters.z,
        uniforms.layout.sunDirectionAndIrradianceScale.xyz);
    float3 radiance = evaluateSpaceSky(
        input.worldRay, ddx(input.worldRay), ddy(input.worldRay), uniforms.layout, sunHeightAboveHorizonRadians);
    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    if (atmospherePressureScale > 0.0) {
        float3 transmittance = float3(1.0);
        const float3 inscatter = evaluateAtmosphericShellRadiance(
            normalize(input.worldRay),
            uniforms.layout.sunDirectionAndIrradianceScale.xyz,
            uniforms.layout.sunDirectionAndIrradianceScale.w,
            uniforms.observerPositionMeters.xyz,
            uniforms.atmosphericShellParameters.z,
            uniforms.atmosphericShellParameters.y,
            atmospherePressureScale,
            asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0)),
            transmittance,
            -1.0);
        radiance = radiance * transmittance + inscatter;
    }
    return float4(encodeLinearToSrgb(applyAgxToneMapping(radiance, uniforms.worldLookAndExposure.w)), 1.0);
}
