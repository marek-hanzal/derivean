// Final post-processing compositor (GTAO+SSGI, cloud/fog bilateral upsample, solar glare & eyelids, underwater, AgX).
import Common;

struct ComposeUniforms {
    float4 sunScreen;      // xy = sun UV [0..1], z = cos(angle to camForward), w = glareStrength
    float4 ocularState;    // x = squint [0..1], y = unused, z = exposure, w = aspect
    float4 sunColorAndSize;// rgb = direct sun color, w = underwaterDepth m
    float4 screenSize;     // xy = fullSize px, z = underwater [0..1], w = elapsedSec
    float4 depthParams;    // x = nearPlane, y = halfW, z = halfH, w = cloudsActive [0/1]
    float4 giParams;       // x = refLum, y = plain [0/1], z = aoActive [0/1], w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<ComposeUniforms> uComp : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sceneHdr : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D sceneDepth : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D cloudTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D fogTex : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D halfDepthTex : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D aoBlurTex : register(t5, space2) : register(s5, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

float3 evalSolarGlare(float3 baseColor, float2 at) {
    float strength = uComp.sunScreen.w;
    bool hasSquint = uComp.ocularState.x > 0.002;
    bool wantGlare = (strength > 0.001) && (uComp.sunScreen.z > 0.25);
    if (!wantGlare && !hasSquint) return baseColor;

    float aspect = max(uComp.ocularState.w, 0.5);
    float3 color = baseColor;
    float squintVis = 0.0;
    float terrainVis = 0.0;
    float glareScale = 0.0;
    bool probedSun = false;
    float rSun = 9.0;

    if (wantGlare) {
        float2 outEdge = max(max(-uComp.sunScreen.xy, uComp.sunScreen.xy - float2(1.0)), float2(0.0));
        float offScreen = length(float2(outEdge.x * aspect, outEdge.y));
        float edgeFade = smoothstep(0.38, 0.0, offScreen);
        float2 delta = float2((at.x - uComp.sunScreen.x) * aspect, at.y - uComp.sunScreen.y);
        rSun = length(delta);

        if (edgeFade > 0.001 && (rSun <= 1.25 || hasSquint)) {
            probedSun = true;
            float2 probeCenter = clamp(uComp.sunScreen.xy, float2(0.003), float2(0.997));
            float2 discStep = float2(0.009 / aspect, 0.009);
            static const float3 taps[5] = {
                float3( 0.000,  0.000, 1.00),
                float3( 0.560,  0.220, 0.75),
                float3(-0.460,  0.480, 0.75),
                float3(-0.380, -0.540, 0.75),
                float3( 0.520, -0.380, 0.75)
            };
            float terrainOpenW = 0.0;
            float cloudOpenW = 0.0;
            for (int k = 0; k < 5; ++k) {
                float2 sUv = clamp(probeCenter + taps[k].xy * discStep, float2(0.001), float2(0.999));
                float d = sceneDepth.SampleLevel(sUv, 0.0).r;
                if (d <= 1e-9) {
                    terrainOpenW += taps[k].z;
                    // Only occlude glare by cloudTex when volumetric clouds are active (avoid stale history alpha; DREV-073).
                    float cTrans = (uComp.depthParams.w > 0.5) ? saturate(cloudTex.SampleLevel(sUv, 0.0).a) : 1.0;
                    cloudOpenW += taps[k].z * cTrans;
                }
            }
            terrainVis = smoothstep(0.0, 1.0, terrainOpenW * 0.25);
            float fogTrans = saturate(fogTex.SampleLevel(probeCenter, 0.0).a);
            float rawVis = (cloudOpenW * 0.25) * fogTrans;
            if (rawVis > 0.001) {
                float vis = smoothstep(0.0, 1.0, rawVis) * edgeFade;
                squintVis = uComp.ocularState.x * vis;

                float3 sunColor = uComp.sunColorAndSize.rgb;
                float sunPeak = max(max(sunColor.r, sunColor.g), max(sunColor.b, 1e-4));
                float3 sunChroma = sunColor / sunPeak;
                float3 tint = lerp(float3(1.0, 0.96, 0.88), sunChroma, 0.65);
                float viewAlign = smoothstep(0.28, 0.90, uComp.sunScreen.z);
                glareScale = vis * strength * viewAlign;

                float3 glareRgb = float3(0.0);
                if (rSun <= 1.25) {
                    float angle = atan2(delta.y, delta.x);
                    float coreBloom = exp(-rSun * 22.0) * 2.15 + exp(-rSun * 6.5) * 0.44;
                    float veiling = (0.015 / (rSun * rSun + 0.015)) * smoothstep(1.22, 0.04, rSun) * 0.36;
                    float directStare = smoothstep(0.68, 0.98, uComp.sunScreen.z);
                    float f1 = sin(angle * 23.0 + 0.7) * 0.34 + sin(angle * 37.0 - 1.9) * 0.28;
                    float f2 = sin(angle * 61.0 + 2.4) * 0.22 + sin(angle * 89.0 - 0.5) * 0.16;
                    float fibres = saturate(0.5 + 0.5 * (f1 + f2));
                    float microCorona = exp(-rSun * 24.0) * (fibres * fibres) * 0.18 * directStare;
                    float haloR = exp(-pow((rSun - 0.078) / 0.024, 2.0));
                    float haloG = exp(-pow((rSun - 0.068) / 0.021, 2.0));
                    float haloB = exp(-pow((rSun - 0.058) / 0.018, 2.0));
                    float3 lenticular = float3(haloR, haloG, haloB) * (0.045 * smoothstep(0.55, 0.96, uComp.sunScreen.z));
                    glareRgb = (tint * (coreBloom + veiling + microCorona) + tint * lenticular) * glareScale;
                }

                if (squintVis > 0.002) {
                    float dazzle = (exp(-rSun * 3.6) * 2.1 + exp(-rSun * 1.25) * 0.48) * squintVis * glareScale;
                    float lashX = exp(-pow(delta.x / 0.022, 2.0));
                    float lashY = exp(-abs(delta.y) * 4.2) * smoothstep(0.008, 0.045, abs(delta.y));
                    float lashFibre = 0.55 + 0.45 * sin(delta.x * 290.0 + delta.y * 14.0);
                    float lashes = lashX * lashY * lashFibre * 0.68 * squintVis * glareScale;
                    glareRgb += tint * (dazzle + lashes);
                }
                color += glareRgb;
            }
        }
    }

    if (hasSquint) {
        // Gate muscular eyelid closure only by steady terrain occlusion + CPU-smoothed cloud transmittance
        // (never instantaneous cloudTex.a), preventing rapid blinking when clouds or time-lapse cross the Sun.
        float facingGate = probedSun ? smoothstep(0.84, 0.92, uComp.sunScreen.z) : 0.0;
        float lidSquint = uComp.ocularState.x * lerp(1.0, terrainVis, facingGate);
        if (lidSquint > 0.002) {
            float dyEdge = abs(at.y - 0.5) * 2.0;
            float arch = dyEdge + 0.18 * pow((at.x - 0.5) * 2.0, 2.0);
            float innerEdge = lerp(1.22, 0.28, lidSquint);
            float outerEdge = lerp(1.42, 0.78, lidSquint);
            float lidMask = smoothstep(innerEdge, outerEdge, arch);
            float lidOpacity = smoothstep(0.0, 0.22, lidSquint) * (0.45 + 0.50 * lidSquint);
            float lidDark = 1.0 - lidMask * lidOpacity;
            float backlitEdge = lidMask * (1.0 - lidMask) * 4.0 * squintVis;
            color = color * lidDark + float3(0.055, 0.016, 0.006) * backlitEdge * glareScale;
        }
    }

    return color;
}

// Combined GTAO+SSGI (Jimenez 2016 multi-bounce AO) + silhouette-safe volumetric cloud & valley fog bilateral upsample (DREV-042).
float3 applyGtaoCloudsAndFog(float3 color, float2 uv, float3 emissiveBloom) {
    float rawD = sceneDepth.SampleLevel(uv, 0.0).r;
    bool isSky = rawD <= 1e-9;
    float fullZ = isSky ? 1e6 : (uComp.depthParams.x / rawD);
    float zC = log2(max(fullZ, 0.01));
    bool wantAo = !isSky && (fullZ <= 850.0) && (uComp.giParams.z > 0.5);
    bool wantClouds = uComp.depthParams.w > 0.5;

    float2 halfSize = max(uComp.depthParams.yz, float2(1.0));
    float2 place = (uv * uComp.screenSize.xy - 0.5) * 0.5;
    float2 corner = floor(place);
    float2 part = saturate(place - corner);

    float4 aoAcc = float4(0.0);
    float aoTot = 0.0;
    float4 clAcc = float4(0.0);
    float clTot = 0.0;
    float4 fogAcc = float4(0.0);
    float fogTot = 0.0;
    for (int dy = 0; dy <= 1; ++dy) {
        for (int dx = 0; dx <= 1; ++dx) {
            float2 hUv = clamp((corner + float2(float(dx), float(dy)) + 0.5) / halfSize, float2(0.0005), float2(0.9995));
            float zSLin = halfDepthTex.SampleLevel(hUv, 0.0).r;
            bool isSkyS = zSLin >= 990000.0;
            float zS = log2(max(zSLin, 0.01));
            float wBase = ((dx == 0) ? (1.0 - part.x) : part.x) * ((dy == 0) ? (1.0 - part.y) : part.y);
            bool behindFg = !isSky && (zSLin > fullZ * 1.25);
            if (wantAo) {
                float zSAo = isSkyS ? (zC + 10.0) : zS;
                float wAo = wBase / (abs(zSAo - zC) * 18.0 + 0.002);
                aoAcc += aoBlurTex.SampleLevel(hUv, 0.0) * wAo;
                aoTot += wAo;
            }
            if (wantClouds) {
                float wCl = behindFg ? 0.0 : (wBase / (abs(zS - zC) * 14.0 + 0.0005));
                clAcc += cloudTex.SampleLevel(hUv, 0.0) * wCl;
                clTot += wCl;
            }
            // Reject half-res fog taps significantly behind a foreground silhouette (zero sky bleed on 2m edges; DREV-042).
            float wFog = behindFg ? 0.0 : (wBase / (abs(zS - zC) * 14.0 + 0.002));
            fogAcc += fogTex.SampleLevel(hUv, 0.0) * wFog;
            fogTot += wFog;
        }
    }

    float3 shaded = color;
    if (wantAo && aoTot > 1e-5) {
        float4 res = aoAcc / aoTot;
        float ao = clamp(res.a, 0.24, 1.0);
        float3 gi = res.rgb;
        float lum = max(dot(color, float3(0.2126, 0.7152, 0.0722)), 1e-5);
        float refSafe = max(uComp.giParams.x, 0.004);
        float3 albedoProxy = clamp(color / max(refSafe, lum * 1.05), float3(0.08), float3(0.88));
        float3 a = 2.0404 * albedoProxy - 0.3324;
        float3 b = -4.7951 * albedoProxy + 0.6417;
        float3 c = 2.7552 * albedoProxy + 0.6903;
        float3 mbAO = max(float3(ao), ((ao * a + b) * ao + c) * ao);
        float directShare = smoothstep(refSafe * 0.45, refSafe * 1.35, lum) * 0.48;
        float3 aoFactor = lerp(mbAO, float3(1.0), directShare);
        float giStrength = ((uComp.giParams.y > 0.5) ? 0.08 : 0.28) * (1.0 - ao * 0.45);
        shaded = color * aoFactor + gi * albedoProxy * giStrength;
    }

    // Add surface HDR emissive halo before clouds/fog/volcanic plumes so atmospheric opacity occludes lava bloom.
    shaded += emissiveBloom;

    if (wantClouds) {
        float4 over = (clTot > 1e-5) ? (clAcc / clTot) : float4(0.0, 0.0, 0.0, 1.0);
        shaded = shaded * over.a + over.rgb;
    }

    if (uComp.screenSize.z < 0.5) {
        float4 fog = (fogTot > 1e-5) ? (fogAcc / fogTot) : float4(0.0, 0.0, 0.0, 1.0);
        shaded = shaded * fog.a + fog.rgb;
    }
    return shaded;
}

// Smooth tight bilinear HDR emissive halo for incandescent terrain/lava/vents/lightning (excludes sky/sun).
float3 evalEmissiveBloom(float2 uv) {
    if (uComp.giParams.y > 0.5) return float3(0.0);
    float resScale = clamp(uComp.screenSize.y / 900.0, 0.75, 2.5);
    float2 stepUv = resScale / max(uComp.screenSize.xy, float2(1.0));
    static const float2 kTaps[12] = {
        float2( 1.25,  0.50), float2(-1.25, -0.50), float2(-0.50,  1.25), float2( 0.50, -1.25),
        float2( 2.50,  1.00), float2(-2.50, -1.00), float2(-1.00,  2.50), float2( 1.00, -2.50),
        float2( 2.25, -2.25), float2(-2.25,  2.25), float2( 2.25,  2.25), float2(-2.25, -2.25),
    };
    float3 acc = float3(0.0);
    const float thresh = 1.85;
    const float knee = 0.55;
    for (int k = 0; k < 12; ++k) {
        float2 sUv = clamp(uv + kTaps[k] * stepUv, float2(0.001), float2(0.999));
        if (sceneDepth.SampleLevel(sUv, 0.0).r <= 1e-9) continue;
        float3 s = sceneHdr.SampleLevel(sUv, 0.0).rgb;
        float lum = max(s.r, max(s.g, s.b));
        float soft = clamp(lum - thresh + knee, 0.0, 2.0 * knee);
        float w = (max(lum - thresh, 0.0) + (soft * soft) / (4.0 * knee + 1e-4)) / max(lum, 1e-4);
        float ringW = k < 4 ? 0.045 : 0.022;
        acc += s * min(w, 1.0) * ringW;
    }
    return acc;
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float3 hdr = sceneHdr.SampleLevel(i.uv, 0.0).rgb;
    float3 emissiveBloom = evalEmissiveBloom(i.uv);
    hdr = applyGtaoCloudsAndFog(hdr, i.uv, emissiveBloom);
    hdr = evalSolarGlare(hdr, i.uv);
    float3 mapped = agxToneMap(hdr, uComp.ocularState.z);
    return float4(linearToSrgb(mapped), 1.0);
}
