import Common;

struct GlobeUniforms {
    float4 camPosAndDist;   // xyz = camera ECEF pos (in planet radii), w = aspect
    float4 camRightAndFov;  // xyz = camera right, w = tanHalfFovY
    float4 camUpAndWeather; // xyz = camera up, w = hasWeather [0/1]
    float4 camFwdAndTime;   // xyz = camera forward, w = elapsedSec
    float4 sunEcefAndLens;  // xyz = unit Sun ECEF, w = lensId (0 = Natural, 1 = Weather)
    float4 playerEcefAndRad;// xyz = unit player ECEF, w = pulse
    float4 j2000EcefX;
    float4 j2000EcefY;
    float4 j2000EcefZ;
};

[[vk::binding(0, 3)]] ConstantBuffer<GlobeUniforms> uGl : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D planetAtlasTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D weatherAtlasTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D milkyWayTex : register(t2, space2) : register(s2, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

float3 j2000ToGal(float3 eq) {
    return float3(
        -0.05487556 * eq.x - 0.87343709 * eq.y - 0.48383502 * eq.z,
         0.49410943 * eq.x - 0.44482963 * eq.y + 0.74698224 * eq.z,
        -0.86766615 * eq.x - 0.19807637 * eq.y + 0.45598378 * eq.z);
}

float2 ecefToUv(float3 n) {
    float lon = atan2(n.y, n.x);
    float lat = asin(clamp(n.z, -1.0, 1.0));
    return float2(frac(lon / TWO_PI + 0.5), 0.5 - lat / PI);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float2 ndc = float2(i.uv.x * 2.0 - 1.0, 1.0 - i.uv.y * 2.0);
    float3 rd = normalize(
        uGl.camFwdAndTime.xyz
        + uGl.camRightAndFov.xyz * (ndc.x * uGl.camPosAndDist.w * uGl.camRightAndFov.w)
        + uGl.camUpAndWeather.xyz * (ndc.y * uGl.camRightAndFov.w));
    float3 ro = uGl.camPosAndDist.xyz;
    float3 sun = normalize(uGl.sunEcefAndLens.xyz);

    // 1. Deep space backdrop: J2000 8K Gaia Milky Way + subtle orbital stars.
    float3 eq = float3(dot(rd, uGl.j2000EcefX.xyz), dot(rd, uGl.j2000EcefY.xyz), dot(rd, uGl.j2000EcefZ.xyz));
    float3 gal = j2000ToGal(normalize(eq));
    float2 mwUv = float2(frac(0.5 - atan2(gal.y, gal.x) / TWO_PI), 0.5 - asin(clamp(gal.z, -1.0, 1.0)) / PI);
    float3 spaceCol = milkyWayTex.Sample(mwUv).rgb * 0.16 + float3(0.004, 0.006, 0.012);

    // 2. Analytic ray-sphere intersection with unit planet sphere (R = 1.0) & outer atmosphere shell (R = 1.055).
    float b = dot(ro, rd);
    float cPlanet = dot(ro, ro) - 1.0;
    float discP = b * b - cPlanet;

    float cAtm = dot(ro, ro) - 1.055 * 1.055;
    float discA = b * b - cAtm;

    float3 col = spaceCol;

    // Outer orbital atmospheric limb halo.
    if (discA > 0.0 && discP < 0.0) {
        float tMid = max(-b, 0.0);
        float3 closest = ro + rd * tMid;
        float rClose = length(closest);
        float limb = exp(-max(rClose - 1.0, 0.0) * 48.0);
        float sunSide = smoothstep(-0.22, 0.35, dot(normalize(closest), sun));
        col += float3(0.22, 0.55, 1.15) * (limb * (0.12 + 0.95 * sunSide));
    }

    if (discP >= 0.0) {
        float tHit = -b - sqrt(discP);
        if (tHit > 0.0) {
            float3 p = ro + rd * tHit;
            float3 N = normalize(p);
            float2 uv = ecefToUv(N);

            float4 surf = planetAtlasTex.Sample(uv);
            float3 albedo = surf.rgb;
            bool isOcean = surf.a < 0.45;

            float ndl = dot(N, sun);
            float dayLit = smoothstep(-0.08, 0.18, ndl);
            float twilight = exp(-pow((ndl + 0.01) / 0.09, 2.0));
            float3 sunCol = lerp(float3(1.0, 0.95, 0.88), float3(1.2, 0.42, 0.16), twilight * 0.7);

            // Ocean specular sun glint from orbit.
            float3 V = -rd;
            float3 H = normalize(V + sun);
            float spec = isOcean ? pow(saturate(dot(N, H)), 48.0) * 0.55 * dayLit : 0.0;

            float3 ground = albedo * (sunCol * max(ndl, 0.0) * 1.65 + float3(0.035, 0.05, 0.085)) + float3(1.0, 0.92, 0.80) * spec;

            // Global weather cloud layer from top half of weatherAtlasTex (R = cloud cover; bottom half holds
            // wind/temp/vort). Query actual atlas height (256 -> top rows [0..127]) so poles never smear (DREV-055).
            if (uGl.camUpAndWeather.w > 0.5) {
                uint aw, ah;
                weatherAtlasTex.GetDimensions(aw, ah);
                float atlasH = max(float(ah), 2.0);
                float2 wxUv = float2(uv.x, clamp(uv.y * 0.5, 0.5 / atlasH, (atlasH * 0.5 - 0.5) / atlasH));
                float4 wx = weatherAtlasTex.Sample(wxUv);
                float cloud = wx.r;
                float3 cloudLit = lerp(float3(0.03, 0.04, 0.07), sunCol * 1.25, saturate(max(ndl, 0.0) * 1.2 + twilight * 0.25));
                ground = lerp(ground, cloudLit, cloud * 0.78);
            }

            // Rayleigh blue atmospheric Fresnel limb glow across sphere edge.
            float fresnel = pow(1.0 - saturate(dot(N, V)), 3.2);
            float3 limbCol = lerp(float3(0.18, 0.48, 0.96), float3(0.95, 0.42, 0.18), twilight * 0.65);
            ground += limbCol * (fresnel * (0.14 + 0.85 * dayLit));

            // Glowing player location pin beacon.
            float angPlayer = acos(clamp(dot(N, normalize(uGl.playerEcefAndRad.xyz)), -1.0, 1.0));
            float pinCore = smoothstep(0.018, 0.008, angPlayer);
            float ringRad = 0.025 + 0.022 * frac(uGl.camFwdAndTime.w * 0.55);
            float pinRing = exp(-pow((angPlayer - ringRad) / 0.005, 2.0)) * (1.0 - frac(uGl.camFwdAndTime.w * 0.55));
            ground = lerp(ground, float3(0.28, 0.85, 1.45), saturate(pinCore + pinRing * 0.85));

            col = ground;
        }
    }

    float3 mapped = agxToneMap(col, 1.05);
    return float4(linearToSrgb(mapped), 1.0);
}
