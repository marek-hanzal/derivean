// 1:1 Slang port of @game/src/sky/fn/gtaoSsgi.ts (Jimenez et al. 2016 GTAO + Mayaux 2018 1-bounce HBIL SSGI).
import Common;

struct GtaoUniforms {
    float4 lensAndFull;  // x = tanHalfFovX, y = tanHalfFovY, z = fullW, w = fullH
    float4 halfAndRef;   // x = halfW, y = halfH, z = refLum, w = farPlane (1e6)
};

[[vk::binding(0, 3)]] ConstantBuffer<GtaoUniforms> uAo : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D halfDepthTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D sceneTex : register(t1, space2) : register(s1, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

float sampleHalfDepth(float2 hPix, float2 halfSize) {
    float2 uv = (clamp(hPix, float2(0.0), halfSize - 1.0) + 0.5) / max(halfSize, float2(1.0));
    return halfDepthTex.SampleLevel(uv, 0.0).r;
}

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float2 fullSize = max(uAo.lensAndFull.zw, float2(1.0));
    float2 halfSize = max(uAo.halfAndRef.xy, float2(1.0));
    float2 invFull = 1.0 / fullSize;
    float2 maxFull = fullSize - 1.0;
    float2 lens = uAo.lensAndFull.xy;
    float skyGate = uAo.halfAndRef.w * 0.99;

    float2 px = floor(input.uv * halfSize);
    float2 hPix = clamp(px, float2(0.0), halfSize - 1.0);
    float zC = sampleHalfDepth(hPix, halfSize);
    if (zC >= skyGate || zC > 850.0) return float4(0.0, 0.0, 0.0, 1.0);

    float2 cUv = (min(hPix * 2.0, maxFull) + 0.5) * invFull;
    float3 pC = float3((cUv.x * 2.0 - 1.0) * lens.x * zC, (1.0 - cUv.y * 2.0) * lens.y * zC, -zC);

    float2 hPixL = clamp(hPix + float2(-1.0,  0.0), float2(0.0), halfSize - 1.0);
    float2 hPixR = clamp(hPix + float2( 1.0,  0.0), float2(0.0), halfSize - 1.0);
    float2 hPixU = clamp(hPix + float2( 0.0, -1.0), float2(0.0), halfSize - 1.0);
    float2 hPixD = clamp(hPix + float2( 0.0,  1.0), float2(0.0), halfSize - 1.0);

    float rawZL = sampleHalfDepth(hPixL, halfSize);
    float rawZR = sampleHalfDepth(hPixR, halfSize);
    float rawZU = sampleHalfDepth(hPixU, halfSize);
    float rawZD = sampleHalfDepth(hPixD, halfSize);

    float zL = (rawZL < skyGate) ? rawZL : zC;
    float zR = (rawZR < skyGate) ? rawZR : zC;
    float zU = (rawZU < skyGate) ? rawZU : zC;
    float zD = (rawZD < skyGate) ? rawZD : zC;

    float2 uvL = (min(hPixL * 2.0, maxFull) + 0.5) * invFull;
    float2 uvR = (min(hPixR * 2.0, maxFull) + 0.5) * invFull;
    float2 uvU = (min(hPixU * 2.0, maxFull) + 0.5) * invFull;
    float2 uvD = (min(hPixD * 2.0, maxFull) + 0.5) * invFull;

    float3 pL = float3((uvL.x * 2.0 - 1.0) * lens.x * zL, (1.0 - uvL.y * 2.0) * lens.y * zL, -zL);
    float3 pR = float3((uvR.x * 2.0 - 1.0) * lens.x * zR, (1.0 - uvR.y * 2.0) * lens.y * zR, -zR);
    float3 pU = float3((uvU.x * 2.0 - 1.0) * lens.x * zU, (1.0 - uvU.y * 2.0) * lens.y * zU, -zU);
    float3 pD = float3((uvD.x * 2.0 - 1.0) * lens.x * zD, (1.0 - uvD.y * 2.0) * lens.y * zD, -zD);

    float3 dx = (abs(zR - zC) < abs(zC - zL)) ? (pR - pC) : (pC - pL);
    float3 dy = (abs(zU - zC) < abs(zC - zD)) ? (pU - pC) : (pC - pD);
    float3 rawN = cross(dx, dy);
    float nLenSq = dot(rawN, rawN);
    if (nLenSq < 1e-12) return float4(0.0, 0.0, 0.0, 1.0);
    float3 N = rawN * rsqrt(nLenSq);
    float3 V = normalize(-pC);
    if (dot(N, V) < 0.0) N = -N;

    float worldRadius = clamp(zC * 0.12, 0.70, 12.0);
    float projScaleHalf = (0.5 * halfSize.y) / max(lens.y * zC, 1e-4);
    float screenRadiusHalf = clamp(worldRadius * projScaleHalf, 1.5, 14.0);

    float ign = frac(52.9829189 * frac(dot(px, float2(0.06711056, 0.00583715))));
    float stepNoise = frac(ign * 7.13 + 0.37);

    float visibility = 0.0;
    float3 giAccum = float3(0.0);

    for (int slice = 0; slice < 2; ++slice) {
        float phi = (float(slice) + ign) * (PI * 0.5);
        float2 omega = float2(cos(phi), sin(phi));

        float3 dirV = float3(omega.x, -omega.y, 0.0);
        float3 orthoDir = dirV - V * dot(dirV, V);
        float orthoLenSq = dot(orthoDir, orthoDir);
        if (orthoLenSq < 1e-8) continue;
        float3 orthoUnit = orthoDir * rsqrt(orthoLenSq);
        float3 axis = normalize(cross(V, orthoUnit));
        float3 projN = N - axis * dot(N, axis);
        float projNLen = max(length(projN), 1e-4);
        float cosGamma = clamp(dot(projN / projNLen, V), -1.0, 1.0);
        float signGamma = (dot(projN, orthoUnit) >= 0.0) ? 1.0 : -1.0;
        float gamma = signGamma * acos(cosGamma);

        float h1 = -1.0;
        float h2 = -1.0;

        for (int side = 0; side < 2; ++side) {
            float sgn = (side == 1) ? 1.0 : -1.0;
            float maxCos = -1.0;
            float prevSin = 0.05;

            for (int stepIdx = 0; stepIdx < 3; ++stepIdx) {
                float t = (float(stepIdx) + 0.35 + 0.65 * stepNoise) * (1.0 / 3.0);
                float2 hOff = omega * (sgn * max(1.0, t * t * screenRadiusHalf));
                float2 sHPix = round(hPix + hOff);
                if (any(sHPix < float2(0.0)) || any(sHPix > halfSize - 1.0)) continue;

                float zS = sampleHalfDepth(sHPix, halfSize);
                if (zS >= skyGate) continue;
                float2 sUv = (min(sHPix * 2.0, maxFull) + 0.5) * invFull;
                float3 pS = float3((sUv.x * 2.0 - 1.0) * lens.x * zS, (1.0 - sUv.y * 2.0) * lens.y * zS, -zS);
                float3 delta = pS - pC;
                float dist2 = dot(delta, delta);
                if (dist2 < 1e-4) continue;
                float dist = sqrt(dist2);

                float elevSin = dot(delta, N) / dist;
                if (elevSin <= 0.06) continue;
                float falloff = saturate((worldRadius - dist) / (worldRadius * 0.78));
                if (falloff <= 0.0) continue;

                float horizonCos = dot(delta, V) / dist;
                float weightedCos = lerp(-1.0, horizonCos, falloff);
                if (weightedCos > maxCos) {
                    float deltaSin = max(0.0, elevSin - prevSin);
                    if (deltaSin > 0.02) {
                        float bounceCap = max(uAo.halfAndRef.z * 4.5, 0.35);
                        float3 bounceCol = min(sceneTex.SampleLevel(sUv, 0.0).rgb, float3(bounceCap));
                        giAccum += bounceCol * (deltaSin * falloff * falloff);
                        prevSin = elevSin;
                    }
                    maxCos = weightedCos;
                }
            }
            if (side == 0) h1 = maxCos; else h2 = maxCos;
        }

        float a1 = gamma + max(-acos(clamp(h1, -1.0, 1.0)) - gamma, -PI * 0.5);
        float a2 = gamma + min( acos(clamp(h2, -1.0, 1.0)) - gamma,  PI * 0.5);
        float sinG = sin(gamma);
        float cosG = cos(gamma);
        float i1 = -cos(2.0 * a1 - gamma) + cosG + 2.0 * a1 * sinG;
        float i2 = -cos(2.0 * a2 - gamma) + cosG + 2.0 * a2 * sinG;
        visibility += projNLen * 0.25 * (i1 + i2);
    }

    float distFade = 1.0 - smoothstep(320.0, 820.0, zC);
    float ao = lerp(1.0, clamp(visibility * 0.5, 0.24, 1.0), distFade);
    float3 gi = giAccum * (0.28 * distFade);
    return float4(gi, ao);
}
