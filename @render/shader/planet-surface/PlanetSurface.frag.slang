#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "world/CameraDisplayTransform.slang"
#include "thermal-globe/ThermalGlobeExposure.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(PlanetSurfaceVertexOutput input) : SV_Target {
    const float sunlight = saturate(dot(normalize(input.radialNormal), uniforms.localSunAndCellsPerSide.xyz));
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight);
    const float3 emission = compressThermalGlobeHighlights(uniforms.emissionRadiance.xyz);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float grain = surfaceGrainGain(input.grainRelativeMeters, uniforms.grainAnchorWholeMeters.xyz);
    return float4(encodeLinearToSrgb(saturate(displayLinear * grain)), 1.0);
}
