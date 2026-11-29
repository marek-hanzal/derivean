import Common;

struct ComposeUniforms {
    float4 sunScreen;      // xy = sun UV [0..1], z = cos(angle to camForward), w = glareStrength
    float4 ocularState;    // x = squint [0..1], y = maxBleach [0..1], z = exposure, w = aspect
    float4 sunColorAndSize;// rgb = direct sun color, w = underwaterDepth m
    float4 screenSize;     // xy = fullSize px, z = underwater [0..1], w = elapsedSec
    float4 depthParams;    // x = nearPlane, y = halfW, z = halfH, w = cloudsActive [0/1]
    float4 bleach[6];      // xy = retinal UV, z = strength [0..1], w = age s
};

[[vk::binding(0, 3)]] ConstantBuffer<ComposeUniforms> uComp : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sceneHdr : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D sceneDepth : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D cloudTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D fogTex : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D halfDepthTex : register(t4, space2) : register(s4, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

float3 evalSolarGlare(float3 baseColor, float2 at) {
    float strength = uComp.sunScreen.w;
    bool hasBleach = uComp.ocularState.y > 0.002;
    bool hasSquint = uComp.ocularState.x > 0.002;
    bool wantGlare = (strength > 0.001) && (uComp.sunScreen.z > 0.25);
    if (!wantGlare && !hasBleach && !hasSquint) return baseColor;

    float aspect = max(uComp.ocularState.w, 0.5);
    float3 color = baseColor;
    float squintVis = 0.0;
    float sunVis = 0.0;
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
            float openW = 0.0;
            for (int k = 0; k < 5; ++k) {
                float2 sUv = clamp(probeCenter + taps[k].xy * discStep, float2(0.001), float2(0.999));
                float d = sceneDepth.SampleLevel(sUv, 0.0).r;
                if (d <= 1e-9) {
                    // Only occlude glare by cloudTex when volumetric clouds are active (avoid stale history alpha; DREV-073).
                    float cTrans = (uComp.depthParams.w > 0.5) ? saturate(cloudTex.SampleLevel(sUv, 0.0).a) : 1.0;
                    openW += taps[k].z * cTrans;
                }
            }
            float fogTrans = saturate(fogTex.SampleLevel(probeCenter, 0.0).a);
            float rawVis = (openW * 0.25) * fogTrans;
            if (rawVis > 0.001) {
                float vis = smoothstep(0.0, 1.0, rawVis) * edgeFade;
                sunVis = smoothstep(0.0, 1.0, rawVis);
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
        float facingGate = probedSun ? smoothstep(0.84, 0.92, uComp.sunScreen.z) : 0.0;
        float lidSquint = uComp.ocularState.x * lerp(1.0, sunVis, facingGate);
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

    if (hasBleach) {
        float totalAtten = 1.0;
        float3 totalTint = float3(1.0);
        float3 eigenGlow = float3(0.0);
        float sunMask = smoothstep(0.025, 0.11, rSun);
        for (int k = 0; k < 6; ++k) {
            float4 sp = uComp.bleach[k];
            if (sp.z <= 0.003) continue;
            float rRet = length(float2((at.x - sp.x) * aspect, at.y - sp.y));
            if (rRet >= 0.13) continue;
            float spotVis = sp.z * (1.0 - 0.65 * squintVis) * sunMask;
            if (spotVis <= 0.002) continue;
            float agePhase = saturate(sp.w / 4.5);
            float coreBleach = exp(-pow(rRet / 0.024, 2.0));
            float ringBleach = exp(-pow((rRet - 0.036) / 0.014, 2.0));
            float3 coreHue = lerp(float3(0.76, 0.56, 1.18), float3(0.62, 0.96, 0.90), agePhase);
            float3 ringHue = lerp(float3(0.68, 1.14, 1.12), float3(0.78, 1.08, 0.82), agePhase);
            float3 eigenCore = lerp(float3(0.024, 0.008, 0.040), float3(0.006, 0.022, 0.018), agePhase);
            float3 eigenRing = lerp(float3(0.006, 0.026, 0.024), float3(0.005, 0.016, 0.010), agePhase);
            totalAtten *= 1.0 - coreBleach * spotVis * 0.72;
            totalTint *= lerp(float3(1.0), coreHue, coreBleach * spotVis * 0.78)
                       * lerp(float3(1.0), ringHue, ringBleach * spotVis * 0.45);
            eigenGlow += eigenCore * (coreBleach * spotVis) + eigenRing * (ringBleach * spotVis);
        }
        color = color * max(totalAtten, 0.18) * totalTint + eigenGlow;
    }
    return color;
}

// Depth-aware 4-tap bilateral upsample of half-res clouds & fog using halfDepthTex so ridges/silhouettes
// stay razor-sharp with zero background bleed across depth discontinuities (DREV-042).
void sampleHalfResBilateral(float2 uv, bool sampleClouds, out float4 outCloud, out float4 outFog) {
    float rawD = sceneDepth.SampleLevel(uv, 0.0).r;
    bool ownSky = rawD <= 1e-9;
    float fullZ = ownSky ? 1e6 : (uComp.depthParams.x / rawD);
    float logFull = log2(max(fullZ, 0.1));

    float2 halfSize = max(uComp.depthParams.yz, float2(1.0));
    float2 fullPix = uv * uComp.screenSize.xy;
    float2 halfCoord = (fullPix - 0.5) * 0.5;
    float2 base = floor(halfCoord);
    float2 f = saturate(halfCoord - base);

    float4 cloudSum = float4(0.0);
    float4 fogSum = float4(0.0);
    float wSum = 0.0;
    for (int dy = 0; dy <= 1; ++dy) {
        for (int dx = 0; dx <= 1; ++dx) {
            float2 hUv = clamp((base + float2(float(dx), float(dy)) + 0.5) / halfSize, float2(0.0005), float2(0.9995));
            float hz = halfDepthTex.SampleLevel(hUv, 0.0).r;
            bool tapSky = hz >= 5e5;
            float dw = 0.0;
            if (ownSky && tapSky) {
                dw = 1.0;
            } else if (!ownSky && !tapSky) {
                float dLog = abs(log2(max(hz, 0.1)) - logFull);
                // Reject half-res taps significantly behind a foreground edge.
                dw = (hz > fullZ * 1.28) ? 0.0 : exp(-dLog * dLog * 18.0);
            }
            float bw = ((dx == 0) ? (1.0 - f.x) : f.x) * ((dy == 0) ? (1.0 - f.y) : f.y);
            float w = bw * dw;
            if (w > 1e-5) {
                if (sampleClouds) cloudSum += cloudTex.SampleLevel(hUv, 0.0) * w;
                fogSum += fogTex.SampleLevel(hUv, 0.0) * w;
                wSum += w;
            }
        }
    }
    if (wSum > 1e-5) {
        outCloud = sampleClouds ? (cloudSum / wSum) : float4(0.0, 0.0, 0.0, 1.0);
        outFog = fogSum / wSum;
    } else {
        // Isolated sub-half-res foreground edge with all 4 half-res neighbors in sky: apply zero background bleed.
        outCloud = float4(0.0, 0.0, 0.0, 1.0);
        outFog = float4(0.0, 0.0, 0.0, 1.0);
    }
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float3 hdr = sceneHdr.SampleLevel(i.uv, 0.0).rgb;

    // 1 & 2. Depth-aware bilateral composite of half-res 3D volumetric clouds & heterogeneous valley fog/rainbows (DREV-042).
    float4 cloud;
    float4 fog;
    bool cloudsOn = uComp.depthParams.w > 0.5;
    sampleHalfResBilateral(i.uv, cloudsOn, cloud, fog);
    if (cloudsOn) hdr = hdr * cloud.a + cloud.rgb;
    hdr = hdr * fog.a + fog.rgb;

    // 3. Underwater Beer-Lambert depth absorption + subtle caustic sun-shaft shimmer.
    if (uComp.screenSize.z > 0.5) {
        float depthM = max(uComp.sunColorAndSize.w, 0.0);
        float3 absorb = exp(-float3(0.36, 0.055, 0.018) * (1.2 + depthM * 0.65));
        float shaft = 0.5 + 0.5 * sin(i.uv.x * 28.0 + uComp.screenSize.w * 1.4 + sin(i.uv.y * 8.0));
        float3 scatter = float3(0.006, 0.032, 0.048) * (0.75 + 0.35 * shaft * (1.0 - i.uv.y));
        hdr = hdr * absorb + scatter * (1.0 - absorb * 0.5);
    }

    hdr = evalSolarGlare(hdr, i.uv);
    float3 mapped = agxToneMap(hdr, uComp.ocularState.z);
    return float4(linearToSrgb(mapped), 1.0);
}
