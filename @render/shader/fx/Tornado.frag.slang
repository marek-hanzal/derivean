// Depth-aware 3D volumetric Supercell Tornado & Rotating Wall Cloud raymarcher.
// Outputs premultiplied (scattered, transmittance) into half-res fogColor before alpha-over fog compositing:
// foreground terrain occludes via halfDepthTex, foreground clouds occlude via frontCloudTrans (DREV-027),
// and zero temporal reprojection guarantees sharp motion without ghosting.
import Common;
import Atmosphere;
import CloudDensity;

struct TornadoUniforms {
    CloudSky sky;
    float4 eyeRenderAndClouds; // xyz = eye in render space (m), w = hasClouds [0/1]
    float4 camForwardAndNear;  // xyz = camera forward unit vector, w = nearPlane
    float4 basePosAndBoundR;   // xyz = funnel ground pos in render space (m), w = boundR (m)
    float4 funnelMeta;         // x = height (m), y = tipRadiusNorm, z = strength [0..1], w = unused
    float4 spinMeta;           // x = timeSec, y = spinSign (+1/-1), z = lightningFlash, w = dustShare [0..1]
    float4 lifeMeta;           // x = touchdown [0..1], y = ropeOut [0..1], z = groundContact [0..1], w = unused
    float4 tornadoVortex;      // xz = vortex render pos, y = phase time, w = signed intensity
    float4 skySide;            // rgb = sunward horizon sky ambient, w = unused
    float4 groundAmbient;      // rgb = ground bounce radiance, w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<TornadoUniforms> uTor : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(0, 2)]] Sampler2DArray bandsTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D shapesTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler3D detailsTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D levelsTex : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D halfDepthTex : register(t4, space2) : register(s4, space2);

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float strength = uTor.funnelMeta.z;
    if (uSky.sunDiscAndPlain.w > 0.5 || strength <= 0.01) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }

    float3 direction = normalize(input.ray);
    float3 camWorld = uTor.eyeRenderAndClouds.xyz;
    float3 basePos = uTor.basePosAndBoundR.xyz;
    float boundR = max(uTor.basePosAndBoundR.w, 120.0);
    float height = max(uTor.funnelMeta.x, 900.0);
    float tipNorm = uTor.funnelMeta.y;

    // Fast analytic ray vs bounding cylinder test (skips 95%+ of pixels in ~6 ops with zero texture fetches).
    float3 invScale = float3(1.0 / boundR, 1.0 / height, 1.0 / boundR);
    float3 o = (camWorld - basePos) * invScale;
    float3 d = direction * invScale;
    float a = d.x * d.x + d.z * d.z;
    float t0 = -1e9;
    float t1 = 1e9;
    if (a > 1e-10) {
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
    if (abs(d.y) > 1e-6) {
        float ty0 = -o.y / d.y;
        float ty1 = (1.0 - o.y) / d.y;
        t0 = max(t0, min(ty0, ty1));
        t1 = min(t1, max(ty0, ty1));
    } else if (o.y < 0.0 || o.y > 1.0) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }

    float cosFwd = max(dot(direction, uTor.camForwardAndNear.xyz), 0.1);
    float viewZ = halfDepthTex.SampleLevel(input.uv, 0.0).r;
    float sceneDist = min(viewZ / cosFwd, 192000.0);

    t0 = max(t0, 0.5);
    t1 = min(t1, sceneDist);
    if (t1 <= t0) return float4(0.0, 0.0, 0.0, 1.0);

    const int STEPS = 32;
    float dt = (t1 - t0) / float(STEPS);
    float timeSec = uTor.spinMeta.x;
    float spinSign = uTor.spinMeta.y;
    float flash = uTor.spinMeta.z;
    float dustShare = uTor.spinMeta.w;
    float touchdown = saturate(uTor.lifeMeta.x);
    float ropeOut = saturate(uTor.lifeMeta.y);
    float groundContact = saturate(uTor.lifeMeta.z);
    float hFloor = (1.0 - touchdown) * 0.72;
    float ropeFlex = 1.0 + ropeOut * 0.95;

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float3 sunLight = uSky.sunLightAndExp.rgb * (1.0 - uSky.sunDirAndEclipse.w * 0.96);
    float3 skyLight = uSky.skyAmbientAndSea.rgb;
    float3 skySide = uTor.skySide.rgb;
    float3 groundLight = uTor.groundAmbient.rgb;
    float4 airVeil = float4(uSky.airVeilColor.rgb, uSky.groundLightAndVeil.w);

    float3 scattered = float3(0.0);
    float trans = 1.0;

    for (int i = 0; i < STEPS; ++i) {
        if (trans < 0.015) break;
        float t = t0 + (float(i) + 0.5) * dt;
        float3 p = o + d * t;
        float h = saturate(p.y);

        // Sinuous flexing spine (intensifies in late rope-out stage) + helical mesocyclone twist.
        float bend = sin(h * PI) * (0.28 + 0.72 * h) * ropeFlex;
        float sx = sin(timeSec * 0.42 + h * 4.4) * 0.19 * bend + cos(timeSec * 0.95 - h * 7.0) * 0.035 * bend;
        float sz = cos(timeSec * 0.37 + h * 3.9 + 1.2) * 0.19 * bend + sin(timeSec * 0.88 - h * 6.5) * 0.035 * bend;
        float2 rel = float2(p.x - sx, p.z - sz);
        float r = length(rel);

        // Fused supercell geometry: boiling ground debris wedge + twisting trunk + rotating wall-cloud collar.
        float debrisSkirt = exp(-h * 9.0) * 0.34 * groundContact;
        float trunkThin = lerp(1.0, 0.30, ropeOut);
        float trunkProfile = lerp(tipNorm * trunkThin, 0.25 * trunkThin, pow(h, 0.65));
        float wallCollar = pow(smoothstep(0.54, 0.96, h), 1.35) * 0.68;
        float outerR = trunkProfile + debrisSkirt + wallCollar;

        float collarMask = smoothstep(0.50, 0.72, h);
        float trunkMask = smoothstep(hFloor - 0.06, hFloor + 0.05, h);
        float stageMask = max(collarMask, trunkMask);

        if (r < outerR * 1.60 && stageMask > 0.005) {
            float phi = (dot(rel, rel) > 1e-10) ? atan2(rel.y, rel.x) : 0.0;
            float twistSpeed = lerp(1.9, 3.6, 1.0 - h);
            float ang = spinSign * (timeSec * twistSpeed + h * 10.5);
            float ca = cos(ang);
            float sa = sin(ang);
            float2 rotXZ = float2(rel.x * ca - rel.y * sa, rel.x * sa + rel.y * ca);

            float3 nCoord1 = float3(rotXZ * (2.2 / max(outerR, 0.10)), h * 4.2 - timeSec * 0.68);
            float3 nCoord2 = float3(rotXZ * (5.4 / max(outerR, 0.10)) + float2(0.37, 0.61), h * 9.0 - timeSec * 1.35);
            float2 n1 = shapesTex.SampleLevel(nCoord1, 0.0).rg;
            float2 n2 = shapesTex.SampleLevel(nCoord2, 0.0).rg;
            float helixRib = 0.5 + 0.5 * sin(phi * 3.0 + spinSign * (h * 19.0 + timeSec * 5.2) + n1.r * 3.2);
            float ribWeight = (1.0 - smoothstep(0.58, 0.88, h)) * 0.45 + 0.25;
            float turbR = outerR * (0.76 + 0.46 * n1.r + 0.22 * (n2.g - 0.5) + 0.16 * (helixRib - 0.5) * ribWeight);

            float radial = 1.0 - smoothstep(turbR * 0.28, turbR * 1.12, r);
            float coreMass = 0.78 + 0.22 * smoothstep(0.0, turbR * 0.40, r);
            float topBlend = 1.0 - smoothstep(0.90, 1.0, h);
            float softContact = smoothstep(0.0, 14.0, sceneDist - t);
            float dens = radial * coreMass * topBlend * softContact * stageMask * (0.52 + 0.85 * n1.g + 0.35 * n2.r) * strength;

            if (dens > 0.004) {
                float sigma = dens * (0.048 / max(outerR * boundR / 90.0, 0.42));
                float passT = exp(-sigma * dt);

                float skirtW = exp(-h * 8.0) * (0.62 + 0.38 * dustShare);
                float collarW = smoothstep(0.55, 0.92, h);
                float3 funnelCol = lerp(float3(0.055, 0.068, 0.088), float3(0.24, 0.28, 0.33),
                                        smoothstep(0.15, 0.80, n1.r * 0.65 + helixRib * 0.35));
                float3 wallCol = lerp(float3(0.045, 0.055, 0.075), float3(0.16, 0.19, 0.23), n1.g);
                float3 debrisCol = lerp(float3(0.18, 0.14, 0.10), float3(0.46, 0.31, 0.18), dustShare);
                float3 albedo = lerp(lerp(funnelCol, wallCol, collarW), debrisCol, skirtW);

                float3 nRaw = float3(rel.x, 0.22 * (h - 0.45), rel.y);
                float3 wallN = (dot(nRaw, nRaw) > 1e-8) ? normalize(nRaw) : float3(1.0, 0.0, 0.0);
                float sunSide = max(dot(wallN, sunDir), 0.0);
                float rim = pow(saturate(1.0 - abs(dot(wallN, direction))), 2.2);
                float coreFlash = exp(-r * r / max(outerR * outerR * 0.45, 0.02)) * (0.45 + 0.55 * collarW);
                float3 internalBolt = float3(0.68, 0.82, 1.45) * (flash * (0.28 + 0.72 * coreFlash));
                float directPass = 1.0 - 0.82 * airVeil.w;
                const float invPi = 0.31831;

                float3 lit = albedo * ((skyLight * (0.55 + 0.45 * rim) + skySide * (0.45 + 0.55 * rim)
                           + groundLight * (0.40 * skirtW) + sunLight * (0.95 * sunSide * directPass)) * invPi)
                           + internalBolt * (0.25 + 0.65 * n1.g);

                scattered += trans * (1.0 - passT) * lit;
                trans *= passT;
            }
        }
    }

    if (trans >= 0.999) return float4(0.0, 0.0, 0.0, 1.0);

    // Distance atmospheric storm-air fade.
    float farHaze = 1.0 - exp(-t0 * 0.000045);
    float3 hazeCol = lerp(skySide * 0.31831, airVeil.rgb, airVeil.w * 0.85);
    float3 hazed = lerp(scattered, hazeCol * (1.0 - trans), farHaze * 0.65);

    // Foreground cloud occlusion: attenuate funnel by intervening low/mid cloud optical depth along [0, t0] (DREV-027).
    float frontCloudTrans = 1.0;
    float hasClouds = uTor.eyeRenderAndClouds.w;
    if (hasClouds > 0.5 && t0 > 120.0) {
        float sphereRadius = uSky.skyGlowAndRadius.w;
        float inv2R = (sphereRadius > 1000.0) ? (0.5 / sphereRadius) : 0.0;
        float fDt = t0 / 8.0;
        float frontTau = 0.0;
        for (int fi = 0; fi < 8; ++fi) {
            float ft = (float(fi) + 0.5) * fDt;
            float3 fp = camWorld + direction * ft;
            float2 fdxz = fp.xz - camWorld.xz;
            float3 fpSph = float3(fp.x, fp.y + dot(fdxz, fdxz) * inv2R, fp.z);
            for (int fb = 0; fb < 2; ++fb) {
                float4 fRange = cloudRange(uTor.sky, fb);
                if (fRange.z <= 0.0) continue;
                float3 fpDef = deformWallCloud(fpSph, uTor.tornadoVortex, fb).xyz;
                float fDens = max(bandCloudOf(uTor.sky, bandsTex, shapesTex, detailsTex, levelsTex,
                                              fb, fRange, smallRepeat(fb), cloudWind(uTor.sky, fb), cloudDrift(uTor.sky, fb),
                                              fpDef, cloudCell(uTor.sky, fpDef), 0.0, 0.0, 1.0).x, 0.0);
                frontTau += fDens * fDt;
            }
            if (frontTau > 6.0) break;
        }
        frontCloudTrans = exp(-frontTau);
    }

    float outTrans = lerp(1.0, saturate(trans), frontCloudTrans);
    float3 outScatter = hazed * frontCloudTrans;
    return float4(outScatter, outTrans);
}
