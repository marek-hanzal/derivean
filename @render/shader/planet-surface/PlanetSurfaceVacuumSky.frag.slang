// Dedicated airless-vacuum planet-surface sky fragment shader: compiles only the space sky without atmospheric
// scattering or volumetric cloud register overhead so vacuum frames sustain peak GPU threadgroup occupancy.
#include "planet-surface/PlanetSurfaceSkyOutput.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("fragment")]
float4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const PlanetSurfaceSkyRayContext rayContext = buildPlanetSurfaceSkyRayContext(uniforms, input.worldRay);

    float3 spaceSkyRadiance = float3(0.0, 0.0, 0.0);
    if (!rayContext.occludedBySolidPlanet) {
        spaceSkyRadiance = evaluateSpaceSky(
            input.worldRay, rightRayStep, downRayStep, uniforms.layout,
            rayContext.sunHeightAboveHorizonRadians, rayContext.observerUpDirection, 1.0);
    }
    return resolvePlanetSurfaceSkyDisplayOutput(spaceSkyRadiance, uniforms, input.clipPosition.xy);
}
