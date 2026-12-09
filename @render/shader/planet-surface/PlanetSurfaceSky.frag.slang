#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 radiance = evaluatePreviewSpaceSky(input.worldRay, ddx(input.worldRay), ddy(input.worldRay), uniforms.layout);
    return float4(encodeLinearToSrgb(applyAgxToneMapping(radiance, 0.94)), 1.0);
}
