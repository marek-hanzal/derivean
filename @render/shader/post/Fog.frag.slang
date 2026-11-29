import Common;
import Atmosphere;

struct FogFragUniforms {
    float4 eyeWorldAndTime; // xyz = world eye (m), w = elapsed time s
    float4 fogParams;       // x = density (1/m), y = heightScale (m), z = baseHeight (m), w = nearPlane
    float4 weatherParams;   // x = rain [0..1], y = humidity [0..1], z = windX, w = windZ
    float4 camForward;      // xyz = camera forward unit vector, w = unused
    float4 rainbowParams;   // x = gated rainbow strength [0..1] (sun-pierce behind observer * curtain), y = rainStartDistM, zw = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<FogFragUniforms> uFog : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
// Shared half-res linear depth (R32F, m; 1e6 for sky) matching HalfDepth.frag & Compose bilateral upsample (DREV-042).
[[vk::binding(0, 2)]] Sampler2D halfDepthTex : register(t0, space2) : register(s0, space2);

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

float hash3(float3 p) {
    p = frac(p * float3(0.1031, 0.1030, 0.0973));
    p += dot(p, p.yxz + 33.33);
    return frac((p.x + p.y) * p.z);
}

float vnoise(float3 p) {
    float3 i = floor(p);
    float3 f = frac(p);
    f = f * f * (3.0 - 2.0 * f);
    float a = lerp(hash3(i), hash3(i + float3(1, 0, 0)), f.x);
    float b = lerp(hash3(i + float3(0, 1, 0)), hash3(i + float3(1, 1, 0)), f.x);
    float c = lerp(hash3(i + float3(0, 0, 1)), hash3(i + float3(1, 0, 1)), f.x);
    float d = lerp(hash3(i + float3(0, 1, 1)), hash3(i + float3(1, 1, 1)), f.x);
    return lerp(lerp(a, b, f.y), lerp(c, d, f.y), f.z);
}

// Physical 42° primary & 51° secondary rainbow arc strictly gated by direct sunlight piercing behind the
// observer (`strength`) and actual nearest rain-curtain distance (`rainStartDistM`; DREV-027, Met Office).
float3 evalRainbow(float3 dir, float3 sunDir, float strength, float rainStartDistM, float sunLit, float sceneDist, float eclipseCov) {
    if (strength < 0.005 || sunLit < 0.05 || sunDir.y <= 0.01 || sunDir.y >= 0.80) return float3(0.0);
    float rStart = max(rainStartDistM, 22.0);
    float rFade = max(238.0, rStart * 0.25);
    float depthVis = smoothstep(rStart, rStart + rFade, sceneDist);
    if (depthVis <= 0.001) return float3(0.0);
    float antiCos = dot(dir, -sunDir);
    float deg = acos(clamp(antiCos, -1.0, 1.0)) * (180.0 / PI);
    float pR = exp(-pow((deg - 42.3) / 0.85, 2.0));
    float pG = exp(-pow((deg - 41.4) / 0.85, 2.0));
    float pB = exp(-pow((deg - 40.5) / 0.85, 2.0));
    float sR = exp(-pow((deg - 50.6) / 1.15, 2.0)) * 0.32;
    float sG = exp(-pow((deg - 51.7) / 1.15, 2.0)) * 0.32;
    float sB = exp(-pow((deg - 52.8) / 1.15, 2.0)) * 0.32;
    float3 bow = float3(pR + sR, pG + sG, pB + sB);
    // sunLit already carries (1 - eclipseCov) from SkyLight::sunLight; only guard strict totality (DREV-030).
    float sunCap = smoothstep(0.01, 0.08, sunDir.y) * smoothstep(0.80, 0.56, sunDir.y) * ((eclipseCov < 0.995) ? 1.0 : 0.0);
    return bow * (strength * sunLit * sunCap * depthVis * 0.16 * smoothstep(-0.05, 0.06, dir.y));
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    if (uSky.sunDiscAndPlain.w > 0.5) return float4(0.0, 0.0, 0.0, 1.0);

    float3 dir = normalize(i.ray);
    // Read shared half-res linear depth so Fog march and Compose bilateral weights agree on every texel (DREV-042).
    float linZ = halfDepthTex.SampleLevel(i.uv, 0.0).r;
    float cosFwd = max(dot(dir, uFog.camForward.xyz), 0.1);
    float sceneDist = (linZ < 5e5) ? (linZ / cosFwd) : 60000.0;
    float maxDist = min(sceneDist, 4200.0);

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float sunLum = dot(uSky.sunLightAndExp.rgb, float3(0.2126, 0.7152, 0.0722));
    float3 rainbow = evalRainbow(dir, sunDir, uFog.rainbowParams.x, uFog.rainbowParams.y, saturate(sunLum * 0.5), sceneDist, uSky.sunDirAndEclipse.w);

    float baseDens = uFog.fogParams.x;
    if (baseDens <= 1e-6) {
        return float4(rainbow, 1.0);
    }

    float hScale = max(uFog.fogParams.y, 18.0);
    float baseH = uFog.fogParams.z;
    float tTime = uFog.eyeWorldAndTime.w;
    float2 wind = uFog.weatherParams.zw * (tTime * 0.35);

    // Directional Mie forward scatter + twilight crimson + Aurora mist glow.
    float cosSun = dot(dir, sunDir);
    float g = 0.62;
    float mie = ((1.0 - g * g) / pow(max(0.06, 1.0 + g * g - 2.0 * g * cosSun), 1.5)) * 0.18;
    float sunDeg = asin(clamp(sunDir.y, -1.0, 1.0)) * (180.0 / PI);
    float twi = smoothstep(6.0, -1.0, sunDeg) * smoothstep(-8.0, -1.5, sunDeg);
    float3 fogLight = uSky.skyAmbientAndSea.rgb * 0.36
                    + uSky.sunLightAndExp.rgb * (0.28 + mie * 0.85)
                    + float3(0.42, 0.11, 0.08) * (twi * 0.32)
                    + float3(0.03, 0.24, 0.12) * (uSky.auroraParams.w * 0.35 * smoothstep(0.02, -0.08, sunDir.y));

    float jitter = frac(sin(dot(i.uv * float2(931.1, 617.9), float2(12.9898, 78.233))) * 43758.5453);
    const int STEPS = 14;
    float trans = 1.0;
    float3 inscatter = float3(0.0);

    for (int s = 0; s < STEPS; ++s) {
        if (trans < 0.04) break;
        float u0 = float(s) / float(STEPS);
        float u1 = float(s + 1) / float(STEPS);
        // Quadratic distance distribution concentrates samples near foreground valleys while reaching 4.2 km.
        float d0 = u0 * u0 * maxDist;
        float d1 = u1 * u1 * maxDist;
        float dt = d1 - d0;
        float d = d0 + dt * jitter;
        float3 wp = uFog.eyeWorldAndTime.xyz + dir * d;

        float hAbove = max(0.0, wp.y - baseH);
        float hFactor = exp(-hAbove / hScale);
        if (hFactor < 0.02) continue;

        // 2-octave heterogeneous wispy mist patches drifting gently with local wind.
        float3 np = float3((wp.x - wind.x) * 0.0045, wp.y * 0.018, (wp.z - wind.y) * 0.0045);
        float n1 = vnoise(np);
        float n2 = vnoise(np * 2.35 + float3(11.3, 4.7, 19.1));
        float wisp = smoothstep(0.24, 0.82, n1 * 0.65 + n2 * 0.35);

        float ext = baseDens * hFactor * (0.35 + 1.15 * wisp) * dt;
        float stepT = exp(-ext);
        inscatter += trans * fogLight * (1.0 - stepT);
        trans *= stepT;
    }

    return float4(inscatter + rainbow * trans, saturate(trans));
}
