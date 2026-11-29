import Common;

struct PrecipUniforms {
    float4x4 viewProj;
    float4 eyeAndTime;    // xyz = eye render pos, w = elapsed time s
    float4 camRightAndBox;// xyz = camera right, w = box half-size m
    float4 windAndRates;  // x = windX, y = windZ, z = rain [0..1], w = snow [0..1]
    float4 driftXZ;       // xy = pre-integrated rain drift (m), zw = pre-integrated snow drift (m)
};

[[vk::binding(0, 1)]] ConstantBuffer<PrecipUniforms> uPr : register(b0, space1);

struct VSOut {
    float4 pos  : SV_Position;
    float2 quad : TEXCOORD0;
    float  kind : TEXCOORD1; // 0 = rain, 1 = snow
    float  fade : TEXCOORD2;
};

float hash1(uint n) {
    n = (n ^ 61u) ^ (n >> 16u);
    n *= 9u;
    n = n ^ (n >> 4u);
    n *= 0x27d4eb2du;
    return float(n ^ (n >> 15u)) * (1.0 / 4294967296.0);
}

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint id = vid / 6u;
    uint c = vid % 6u;
    static const float2 corners[6] = {
        float2(-1.0, -1.0), float2(1.0, -1.0), float2(1.0, 1.0),
        float2(-1.0, -1.0), float2(1.0, 1.0), float2(-1.0, 1.0)
    };

    float rain = uPr.windAndRates.z;
    float snow = uPr.windAndRates.w;
    // Static particle partitioning prevents any particle from changing fallSpeed mid-air near 0 C!
    bool isSnow = (id & 1u) == 0u;
    float rate = isSnow ? snow : rain;

    VSOut o;
    o.quad = corners[c];
    o.kind = isSnow ? 1.0 : 0.0;
    o.fade = 0.0;

    float seedActive = hash1(id * 3u + 17u);
    float activeFade = smoothstep(seedActive, min(1.0, seedActive + 0.08), rate);
    if (rate <= 0.005 || activeFade <= 0.001) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        return o;
    }

    float box = max(uPr.camRightAndBox.w, 12.0);
    float span = box * 2.0;
    float t = uPr.eyeAndTime.w;
    float fallSpeed = isSnow ? 1.45 : 13.5;

    float3 baseSeed = float3(hash1(id * 7u + 1u), hash1(id * 7u + 2u), hash1(id * 7u + 3u)) * span;
    float2 horizDrift = isSnow ? uPr.driftXZ.zw : uPr.driftXZ.xy;
    float3 drift = float3(horizDrift.x, -fallSpeed * t, horizDrift.y);
    if (isSnow) {
        drift.x += sin(t * 1.8 + float(id) * 0.7) * 0.65;
        drift.z += cos(t * 1.5 + float(id) * 1.1) * 0.65;
    }

    float3 rel = fmod(baseSeed + drift - uPr.eyeAndTime.xyz, span);
    rel = fmod(rel + span, span) - box;
    float3 world = uPr.eyeAndTime.xyz + rel;

    float3 velDir = normalize(float3(uPr.windAndRates.x * 0.12, -1.0, uPr.windAndRates.y * 0.12));
    float wSize = isSnow ? 0.042 : 0.014;
    float hSize = isSnow ? 0.042 : 0.34;

    float3 offset = uPr.camRightAndBox.xyz * (corners[c].x * wSize) - velDir * (corners[c].y * hSize);
    float dist = length(rel);
    o.fade = smoothstep(box, box * 0.35, dist) * smoothstep(0.6, 2.0, dist) * activeFade * saturate(rate * 1.2);
    o.pos = mul(uPr.viewProj, float4(world + offset, 1.0));
    return o;
}
