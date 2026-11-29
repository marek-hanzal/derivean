// Depth-aware 3D volumetric Plinian volcanic eruption column & spreading umbrella cloud raymarcher (Mastin et al. 2009).
// Outputs premultiplied (scattered, transmittance) into half-res gpu.fogColor() before alpha-over fog compositing:
// foreground terrain occludes via halfDepthTex; vent throat radiates blackbody magma glow & dirty-thunderstorm lightning.
import Common;
import Atmosphere;

struct VolcanoPlumeUniforms {
    float4 eyeRenderAndTime;   // xyz = eye in render space (m), w = elapsedSec
    float4 camForwardAndNear;  // xyz = camera forward unit vector, w = nearPlane
    float4 ventPosAndBoundR;   // xyz = vent base in render space (m), w = boundR (m)
    float4 plumeMeta;          // x = heightM, y = umbrellaNorm, z = ventNorm, w = vei
    float4 windAndFlash;       // xy = horizontal wind (east, south m/s), z = lightningFlash, w = ageSec
    float4 skySide;            // rgb = sunward horizon sky ambient, w = unused
    float4 groundAmbient;      // rgb = ground bounce radiance, w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<VolcanoPlumeUniforms> uVolc : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(0, 2)]] Sampler3D shapesTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D detailsTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D halfDepthTex : register(t2, space2) : register(s2, space2);

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float vei = uVolc.plumeMeta.w;
    if (uSky.sunDiscAndPlain.w > 0.5 || vei < 1.0) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }

    float3 direction = normalize(input.ray);
    float3 camWorld = uVolc.eyeRenderAndTime.xyz;
    float3 ventPos = uVolc.ventPosAndBoundR.xyz;
    float boundR = max(uVolc.ventPosAndBoundR.w, 1200.0);
    float height = max(uVolc.plumeMeta.x, 3000.0);
    float umbrellaNorm = clamp(uVolc.plumeMeta.y, 0.15, 0.78);
    float ventNorm = clamp(uVolc.plumeMeta.z, 0.02, 0.25);

    // Analytic ray vs bounding cylinder in normalized plume coordinates (scale-independent direction thresholds).
    float3 invScale = float3(1.0 / boundR, 1.0 / height, 1.0 / boundR);
    float3 o = (camWorld - ventPos) * invScale;
    float3 d = direction * invScale;
    float horizSq = direction.x * direction.x + direction.z * direction.z;
    float a = d.x * d.x + d.z * d.z;
    float t0 = -1e9;
    float t1 = 1e9;
    if (horizSq > 1e-8 && a > 0.0) {
        float b = 2.0 * (o.x * d.x + o.z * d.z);
        float c = o.x * o.x + o.z * o.z - 1.0;
        float disc = b * b - 4.0 * a * c;
        if (disc <= 0.0) return float4(0.0, 0.0, 0.0, 1.0);
        float sq = sqrt(disc);
        t0 = (-b - sq) / (2.0 * a);
        t1 = (-b + sq) / (2.0 * a);
    } else if (o.x * o.x + o.z * o.z >= 1.0) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }
    if (abs(direction.y) > 1e-6) {
        float ty0 = -o.y / d.y;
        float ty1 = (1.0 - o.y) / d.y;
        t0 = max(t0, min(ty0, ty1));
        t1 = min(t1, max(ty0, ty1));
    } else if (o.y < 0.0 || o.y > 1.0) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }

    float cosFwd = max(dot(direction, uVolc.camForwardAndNear.xyz), 0.1);
    float viewZ = halfDepthTex.SampleLevel(input.uv, 0.0).r;
    float sceneDist = min(viewZ / cosFwd, 300000.0);

    t0 = max(t0, 1.0);
    t1 = min(t1, sceneDist);
    if (t1 <= t0) return float4(0.0, 0.0, 0.0, 1.0);

    const int STEPS = 36;
    float dt = (t1 - t0) / float(STEPS);
    float timeSec = uVolc.eyeRenderAndTime.w;
    float2 windXZ = uVolc.windAndFlash.xy;
    float flash = uVolc.windAndFlash.z;
    float ageSec = max(uVolc.windAndFlash.w, 60.0);
    // Rising Plinian column grows rapidly over the first ~10 minutes, then sustains a full stratospheric umbrella.
    float growth = saturate(ageSec / 600.0);
    float activeTop = lerp(0.35, 1.0, growth);
    float2 rawDrift = windXZ * 0.011;
    float driftLen = length(rawDrift);
    float2 windDriftNorm = (driftLen > 0.22) ? (rawDrift * (0.22 / driftLen)) : rawDrift;

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float3 sunLight = uSky.sunLightAndExp.rgb * (1.0 - uSky.sunDirAndEclipse.w * 0.96);
    float3 skyLight = uSky.skyAmbientAndSea.rgb;
    float3 skySide = uVolc.skySide.rgb;
    float3 groundLight = uVolc.groundAmbient.rgb;
    float4 airVeil = float4(uSky.airVeilColor.rgb, uSky.groundLightAndVeil.w);

    float3 scattered = float3(0.0);
    float trans = 1.0;

    for (int i = 0; i < STEPS; ++i) {
        if (trans < 0.015) break;
        float t = t0 + (float(i) + 0.5) * dt;
        float3 p = o + d * t;
        float h = p.y;
        if (h < 0.0 || h > activeTop) continue;
        float hn = h / max(activeTop, 0.05);

        // Wind-bent Plinian spine: vertical gas-thrust jet near vent, bending downwind toward stratospheric anvil.
        float2 spine = windDriftNorm * pow(hn, 1.55);
        float2 rel = float2(p.x - spine.x, p.z - spine.y);
        float r = length(rel);

        // 3-zone Plinian profile: narrow gas-thrust throat + convective billowing stem + wide umbrella anvil.
        float stemR = lerp(ventNorm, ventNorm * 2.9, pow(hn, 0.80));
        float umbrellaBand = smoothstep(0.58, 0.84, hn) * (1.0 - smoothstep(0.92, 1.02, hn));
        float anvilR = umbrellaNorm * pow(umbrellaBand, 0.65);
        // Pyroclastic base surge skirt spreading around the lower vent crater.
        float baseSurge = exp(-hn * 12.0) * ventNorm * 1.85;
        float outerR = max(stemR + baseSurge, anvilR);

        if (r < outerR * 1.48) {
            // Time-invariant nonlinear height warp slows visual rise toward the umbrella without vertical frequency aliasing.
            float hWarp = pow(max(hn, 1e-4), 1.45);
            float3 nCoord1 = float3(rel * (2.6 / max(outerR, 0.08)), hWarp * 3.8 - timeSec * 0.28);
            float3 nCoord2 = float3(rel * (6.2 / max(outerR, 0.08)) + float2(0.41, 0.73), hWarp * 8.4 - timeSec * 0.46);
            float2 n1 = shapesTex.SampleLevel(nCoord1, 0.0).rg;
            float2 n2 = detailsTex.SampleLevel(nCoord2, 0.0).rg;

            // Cauliflower pyroclastic tephra lobes billow strongly along the stem and umbrella edges.
            float turbR = outerR * (0.74 + 0.44 * n1.r + 0.22 * (n2.g - 0.5));
            float radial = 1.0 - smoothstep(turbR * 0.25, turbR * 1.15, r);
            float topCap = 1.0 - smoothstep(0.88, 1.0, hn);
            float softGround = smoothstep(0.0, 28.0, sceneDist - t);
            float dens = radial * topCap * softGround * (0.58 + 0.85 * n1.g + 0.32 * n2.r);

            if (dens > 0.005) {
                float sigma = dens * (0.018 / max(boundR / 3500.0, 0.35));
                float passT = exp(-sigma * dt);

                // Dark basaltic-andesitic ash column with lighter sunlit pumice umbrella lobes.
                float3 ashDark = float3(0.032, 0.030, 0.032);
                float3 ashMid  = float3(0.115, 0.105, 0.098);
                float3 ashTop  = float3(0.240, 0.220, 0.205);
                float3 albedo = lerp(lerp(ashDark, ashMid, smoothstep(0.20, 0.82, n1.r)),
                                     ashTop, smoothstep(0.62, 0.94, hn) * 0.55);

                float3 nRaw = float3(rel.x, 0.32 * (hn - 0.55), rel.y);
                float3 plumeN = (dot(nRaw, nRaw) > 1e-8) ? normalize(nRaw) : float3(0.0, 1.0, 0.0);
                float sunSide = max(dot(plumeN, sunDir), 0.0);
                float rim = pow(saturate(1.0 - abs(dot(plumeN, direction))), 2.0);
                float directPass = 1.0 - 0.80 * airVeil.w;
                const float invPi = 0.31831;

                // Incandescent magmatic vent throat & lava fountain glow radiating into the lower ash column.
                float ventHeat = exp(-hn * 10.5) * exp(-r * r / max(ventNorm * ventNorm * 1.4, 0.002));
                float magmaPulse = 0.82 + 0.18 * sin(timeSec * 3.1 + n2.r * 5.0);
                float veiGlow = clamp((vei - 1.5) * 0.32, 0.35, 1.35);
                float3 magmaEmissive = float3(2.9, 0.56, 0.06) * ventHeat * magmaPulse * veiGlow * (0.65 + 0.70 * n1.r);

                // Dirty-thunderstorm volcanic lightning glowing inside the turbulent tephra stem.
                float coreBolt = exp(-r * r / max(outerR * outerR * 0.42, 0.015)) * smoothstep(0.06, 0.32, hn);
                float3 boltEmissive = float3(0.82, 0.78, 1.35) * (flash * (0.30 + 0.70 * coreBolt) * (0.4 + 0.6 * n1.g));

                float3 lit = albedo * ((skyLight * (0.45 + 0.45 * rim) + skySide * (0.35 + 0.50 * rim)
                           + groundLight * (0.25 * exp(-hn * 4.0)) + sunLight * (1.05 * sunSide * directPass)) * invPi)
                           + magmaEmissive + boltEmissive;

                scattered += trans * (1.0 - passT) * lit;
                trans *= passT;
            }
        }
    }

    if (trans >= 0.999) return float4(0.0, 0.0, 0.0, 1.0);

    // Distance atmospheric perspective so 20-40 km stratospheric plumes sit naturally behind regional haze.
    float farHaze = 1.0 - exp(-t0 * 0.000014);
    float3 hazeCol = lerp(skySide * 0.31831, airVeil.rgb, airVeil.w * 0.75);
    float3 hazed = lerp(scattered, hazeCol * (1.0 - trans), farHaze * 0.58);
    return float4(hazed, saturate(trans));
}
