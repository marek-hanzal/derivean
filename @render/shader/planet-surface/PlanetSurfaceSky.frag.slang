#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("fragment")]
float4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 radiance = evaluateSpaceSky(input.worldRay, ddx(input.worldRay), ddy(input.worldRay), uniforms.layout);
    return float4(encodeLinearToSrgb(applyAgxToneMapping(radiance, uniforms.worldLookAndExposure.w)), 1.0);
}
