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
    const float columnWidth = uniforms.westEmissionAndColumnWidth.w;
    const bool insideColumns = abs(input.heatingPatchMeters.x) < columnWidth &&
        abs(input.heatingPatchMeters.y) < 0.5 * columnWidth;
    const float3 columnEmission = input.heatingPatchMeters.x < 0.0 ?
        uniforms.westEmissionAndColumnWidth.xyz : uniforms.eastEmission.xyz;
    const float3 emission = compressThermalGlobeHighlights(insideColumns ? columnEmission : uniforms.emissionRadiance.xyz);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float grain = surfaceCellGain(input.chartMeters, uniforms.surfaceGrid.xyz);
    return float4(encodeLinearToSrgb(saturate(displayLinear * grain)), 1.0);
}
