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
    const float3 observerUpDirection = length(uniforms.observerPositionMeters.xyz) > 0.0 ?
        normalize(uniforms.observerPositionMeters.xyz) : float3(0.0);
    const float sunHeightAboveHorizonRadians = evaluateSunHeightAbovePlanetLimbRadians(
        uniforms.observerPositionMeters.xyz,
        uniforms.atmosphericShellParameters.z,
        uniforms.layout.sunDirectionAndIrradianceScale.xyz);
    float3 radiance = evaluateSpaceSky(
        input.worldRay, ddx(input.worldRay), ddy(input.worldRay), uniforms.layout,
        sunHeightAboveHorizonRadians, observerUpDirection);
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
            uniforms.atmosphericOptics,
            transmittance,
            -1.0,
            uniforms.layout.eclipseGeometry,
            uniforms.layout.solarDiscAndEclipseModes.w > 0.5);
        radiance = radiance * transmittance + inscatter;
    }
    if (uniforms.atmosphericShellParameters.w > 0.5) {
        const float3 exposedRadiance =
            max(radiance * uniforms.worldLookAndExposure.w, float3(0.0, 0.0, 0.0));
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), 1.0);
    }
    return float4(encodeLinearToDitheredSrgb(
        applyAgxToneMapping(radiance, uniforms.worldLookAndExposure.w), input.clipPosition.xy), 1.0);
}
