#include "thermal-globe/ThermalGlobeUniforms.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(ThermalGlobeVertexOutput input) : SV_Target {
    float3 linearColor = input.linearEmissionColor;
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
        linearColor = lerp(linearColor, float3(0.45, 0.58, 0.72), max(lineWeight.x, lineWeight.y) * 0.14);
    } else {
        const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
        const float radius = uniforms.cameraPositionAndRadius.w;
        const float3 ray = normalize(input.worldRay);
        const float projectedDistance = dot(-cameraPosition, ray);
        const float distanceSquared = dot(cameraPosition, cameraPosition) - projectedDistance * projectedDistance;
        const float signedDistanceSquared = radius * radius - distanceSquared;
        if (projectedDistance <= 0.0 || signedDistanceSquared < 0.0) {
            discard;
        }
    }
    return float4(encodeLinearToSrgb(linearColor), 1.0);
}
