// Flowing Kīlauea 2018 lava channels and rafted crust (docs/credits/volcanism.md).
import Common;
import Atmosphere;
import VolcanicLava;

struct LavaSurfaceUniforms {
    float4 eyeAndTime;
};

[[vk::binding(0, 3)]] ConstantBuffer<LavaSurfaceUniforms> uLava : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);

struct FSIn {
    float4 pos : SV_Position;
    float3 position : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float3 grain : TEXCOORD2;
    float2 surfaceAndDepth : TEXCOORD3;
    nointerpolation float2 velocity : TEXCOORD4;
    nointerpolation float2 coreAndBase : TEXCOORD5;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float pixelSpan = max(length(ddx(input.grain)), length(ddy(input.grain)));
    float depth = saturate(input.surfaceAndDepth.y) * 2.0;
    // Only an exposed side reaches the core or base samples. The top stays
    // at its own measured skin temperature, even over a molten interior.
    float kelvin = depth < 1.0 ? lerp(input.surfaceAndDepth.x, input.coreAndBase.x, depth)
                               : lerp(input.coreAndBase.x, input.coreAndBase.y, depth - 1.0);
    float3 colour = lavaRadiance(uSky, input.position, normalize(input.normal), input.grain,
                                 kelvin, input.velocity, uLava.eyeAndTime.w, pixelSpan, uLava.eyeAndTime.xyz);
    float3 fromEye = input.position - uLava.eyeAndTime.xyz;
    float distance = max(length(fromEye), 1.0e-4);
    return float4(airFade(uSky, colour, fromEye / distance, distance), 1.0);
}
