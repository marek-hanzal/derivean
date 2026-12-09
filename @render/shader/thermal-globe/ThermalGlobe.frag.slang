#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/ThermalGlobeUniforms.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(ThermalGlobeVertexOutput input) : SV_Target {
    const float exposure = 0.94;
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float2 normalizedCoordinates = input.clipCoordinates / uniforms.mapScaleAndVisibility.xy;
        const float2 degreesAtPixel =
            normalizedCoordinates * float2(180.0, 90.0) + degrees(uniforms.temperatureEmissivityAndMapCenter.zw);
        const float2 graticuleDistance = abs(frac(degreesAtPixel / 30.0 + 0.5) - 0.5) * 30.0;
        const float2 graticuleWidth = fwidth(degreesAtPixel);
        if (abs(normalizedCoordinates.x) > 1.0 || abs(degreesAtPixel.y) > 90.0) {
            discard;
        }
        const float2 lineWeight = 1.0 - smoothstep(float2(0.0), graticuleWidth, graticuleDistance);
        const float3 linearEmission = applyAgxToneMapping(input.previewEmissionRadiance, exposure);
        const float3 mapColor = lerp(linearEmission, float3(0.45, 0.58, 0.72), max(lineWeight.x, lineWeight.y) * 0.14);
        return float4(encodeLinearToSrgb(mapColor), 1.0);
    }

    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
    const float radius = uniforms.cameraPositionAndRadius.w;
    const float3 ray = normalize(input.worldRay);
    const float projectedDistance = dot(-cameraPosition, ray);
    const float distanceSquared = dot(cameraPosition, cameraPosition) - projectedDistance * projectedDistance;
    const float signedDistanceSquared = radius * radius - distanceSquared;
    const float halfPixelDistanceSquared = max(0.5 * fwidth(signedDistanceSquared), 1.0e-6);
    const float planetCoverage = projectedDistance > 0.0 ?
        smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, signedDistanceSquared) : 0.0;

    float3 globeColor = float3(0.0);
    if (planetCoverage > 0.0) {
        const float distanceToSurface = projectedDistance - sqrt(max(signedDistanceSquared, 0.0));
        const float3 normal = normalize(cameraPosition + ray * distanceToSurface);
        const float sunlight = saturate(dot(normal, uniforms.spaceSky.sunDirection.xyz));
        const float previewFill = 0.017 + 0.020 * saturate(dot(normal, -ray));
        const float reflectedLight = previewFill + 0.44 * sunlight;
        globeColor = applyAgxToneMapping(input.previewEmissionRadiance + float3(0.86, 0.91, 1.0) * reflectedLight, exposure);
    }
    if (planetCoverage >= 1.0) {
        return float4(encodeLinearToSrgb(globeColor), 1.0);
    }

    // Only the uncovered fraction of a limb pixel can receive light from the distant sky.
    const float3 skyRadiance = evaluatePreviewSpaceSky(input.worldRay, rightRayStep, downRayStep, uniforms.spaceSky);
    const float3 skyColor = applyAgxToneMapping(skyRadiance, exposure);
    return float4(encodeLinearToSrgb(lerp(skyColor, globeColor, planetCoverage)), 1.0);
}
