// Authoritative concentric distant 3D terrain & ocean LOD vertex shader (reversed-Z, exact ECEF-curved mesh).
import Common;

struct HorizonUniforms {
    float4x4 viewProj;
    float4 meshOffsetAndRadius; // xyz = mesh.origin - cam.renderOrigin (render space m), w = planetRadius m
    float4 eyeAndTime;          // xyz = cam.eyeRender, w = elapsedSec
    float4 clipBox;             // xy = settled inner clip minXZ (render space), zw = settled inner clip maxXZ
    float4 cloudPlace0;         // xy = near cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudPlace1;         // xy = far cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudBeyond;         // x = fallback sun cloud trans, y = moon trans, z = aurora trans, w = cover
    float4 params;              // x = innerHalfExtentM, y = outerHalfExtentM, z = seaLevelRenderY, w = unused
};

[[vk::binding(0, 1)]] ConstantBuffer<HorizonUniforms> uHorizon : register(b0, space1);

struct VSIn {
    float4 posFade     : TEXCOORD0; // xyz = curved local pos relative to mesh origin (m), w = distanceFade [0..1]
    float4 normalRough : TEXCOORD1; // xyz = smooth unit normal, w = roughness [0..1]
    float4 colorFlags  : TEXCOORD2; // rgb = linear RGB albedo, w = float(HorizonFlag* bitmask)
};

struct VSOut {
    float4 clip        : SV_Position;
    float3 renderPos   : TEXCOORD0; // curved render-space position (m)
    float3 normal      : TEXCOORD1;
    float3 color       : TEXCOORD2;
    float3 surfWeights : TEXCOORD3; // x = water, y = ice, z = molten
    float2 fadeRough   : TEXCOORD4; // x = distanceFade, y = roughness
};

[shader("vertex")]
VSOut vsMain(VSIn v) {
    float3 renderPos = uHorizon.meshOffsetAndRadius.xyz + v.posFade.xyz;
    uint flags = uint(round(max(v.colorFlags.w, 0.0)));

    VSOut o;
    o.clip = mul(uHorizon.viewProj, float4(renderPos, 1.0));
    o.renderPos = renderPos;
    o.normal = v.normalRough.xyz;
    o.color = v.colorFlags.rgb;
    o.surfWeights = float3(
        (flags & 1u) != 0u ? 1.0 : 0.0, // HorizonFlagWater
        (flags & 2u) != 0u ? 1.0 : 0.0, // HorizonFlagIce
        (flags & 8u) != 0u ? 1.0 : 0.0  // HorizonFlagMolten
    );
    o.fadeRough = float2(v.posFade.w, v.normalRough.w);
    return o;
}
