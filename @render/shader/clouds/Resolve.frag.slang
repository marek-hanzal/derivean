// 1:1 port of @game/src/clouds/fn/resolveNode.ts: depth-consistent temporal cloud reprojection (zero -0.25 drift; DREV-042).
struct CloudResolveUniforms {
    float4x4 pastClip;
    float4 pastMoved;
    float4 eyeAndDatum;    // xyz = render-space eye, w = datum (renderOrigin.y)
    float4 range0;
    float4 range1;
    float4 range2;
    float4 sizesAndPersist;// xy = halfSize px, zw = fullSize px
    float4 texelAndPersist;// xy = 1/halfSize, z = persistence [0..0.93], w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<CloudResolveUniforms> uRes : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D marchedTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D rememberedTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D halfDepthTex : register(t2, space2) : register(s2, space2);

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float2 at = input.uv;
    float3 direction = normalize(input.ray);
    float4 now = marchedTex.SampleLevel(at, 0.0);

    float persistence = uRes.texelAndPersist.z;
    if (persistence <= 0.001) return now;

    float reach = 40000.0;
    for (int band = 0; band < 3; ++band) {
        float4 range = (band == 0) ? uRes.range0 : ((band == 1) ? uRes.range1 : uRes.range2);
        if (range.z <= 0.0) continue;
        float low = range.x - uRes.eyeAndDatum.w - uRes.eyeAndDatum.y;
        float high = range.y - uRes.eyeAndDatum.w - uRes.eyeAndDatum.y;
        float enter = 800.0;
        if (low > 0.0) enter = low / max(direction.y, 0.0001);
        else if (high < 0.0) enter = high / min(direction.y, -0.0001);
        if (enter > 0.0) reach = min(reach, enter);
    }

    float4 turned = mul(uRes.pastClip, float4(direction * reach, 1.0));
    float4 clip = turned + uRes.pastMoved;
    float2 past = float2(clip.x / max(clip.w, 1e-6) * 0.5 + 0.5, 0.5 - clip.y / max(clip.w, 1e-6) * 0.5);

    float2 halfSize = uRes.sizesAndPersist.xy;
    float2 fullSize = uRes.sizesAndPersist.zw;
    float2 pastHalfCoord = (past * fullSize - 0.5) * 0.5;
    float2 pastTex = (pastHalfCoord + 0.5) / max(halfSize, float2(1.0));
    bool found = (clip.w > 0.0) && all(past > float2(0.0)) && all(past < float2(1.0))
              && all(pastTex > float2(0.0)) && all(pastTex < float2(1.0));
    if (!found) return now;

    float4 rawBefore = rememberedTex.SampleLevel(pastTex, 0.0);
    // Clear-sky & foreground-terrain fast early-out.
    if (now.a > 0.9995 && rawBefore.a > 0.9995
        && max(now.r, max(now.g, now.b)) < 1e-4
        && max(rawBefore.r, max(rawBefore.g, rawBefore.b)) < 1e-4) {
        return now;
    }

    float2 texel = uRes.texelAndPersist.xy;
    float2 unmoved = float2(turned.x, -turned.y) / max(turned.w, 1e-6) * 0.5;
    float parallax = (clip.w > 0.0 && turned.w > 0.0) ? length((past - unmoved - 0.5) / max(texel, float2(1e-5))) : 1000.0;
    float fast = smoothstep(1.0, 4.0, parallax);

    float zNow = halfDepthTex.SampleLevel(at, 0.0).r;
    float logNow = log2(max(zNow, 0.1));

    float4 least = now;
    float4 most = now;
    bool onSilhouette = false;
    for (int y = -1; y <= 1; ++y) {
        for (int x = -1; x <= 1; ++x) {
            if (x == 0 && y == 0) continue;
            float2 nUv = clamp(at + float2(float(x), float(y)) * texel, float2(0.001), float2(0.999));
            float zN = halfDepthTex.SampleLevel(nUv, 0.0).r;
            if (abs(log2(max(zN, 0.1)) - logNow) > 0.35) {
                onSilhouette = true;
                continue;
            }
            float4 beside = marchedTex.SampleLevel(nUv, 0.0);
            least = min(least, beside);
            most = max(most, beside);
        }
    }

    float zPast = halfDepthTex.SampleLevel(clamp(pastTex, float2(0.001), float2(0.999)), 0.0).r;
    bool crossedDepth = abs(log2(max(zPast, 0.1)) - logNow) > 0.35;

    float histPeak = max(rawBefore.r, max(rawBefore.g, rawBefore.b));
    float peakLum = max(max(most.r, max(most.g, most.b)), max(histPeak * (1.0 - fast) * 0.35, 0.004));
    float edgeTight = (onSilhouette || crossedDepth) ? 0.15 : 1.0;
    float baseSlack = lerp(0.08, 0.01, fast) * edgeTight;
    float rgbSlack = peakLum * lerp(0.11, 0.015, fast) * edgeTight;
    float4 slack = (most - least) * lerp(0.75, 0.25, fast) + float4(rgbSlack, rgbSlack, rgbSlack, baseSlack);

    float effPersistence = persistence;
    if (onSilhouette || crossedDepth) {
        float disoccluded = smoothstep(0.05, 0.20, abs(rawBefore.a - now.a));
        effPersistence *= (1.0 - disoccluded);
    }
    float4 before = clamp(rawBefore, least - slack, most + slack);
    return lerp(now, before, effPersistence);
}
