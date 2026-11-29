// 1:1 Slang port of DeRivean 3D volumetric OVATION Prime aurora (`AuroraVault.ts` + `auroraReflect.ts`):
// 18-step raymarch through Earth's thermosphere (92..340 km) along curved magnetic dipole L-shells
// (cos^2(lambda_m)/r = const), producing vertical glowing curtains, overhead magnetic coronas, and orbital rings.
import Common;
import Atmosphere;

struct AuroraUniforms {
    float4 camRightAndLensX; // xyz = camera right, w = tanHalfFovY * aspect
    float4 camUpAndLensY;    // xyz = camera up,    w = tanHalfFovY
    float4 camForward;       // xyz = camera forward, w = unused
    float4 ecefEast;         // xyz = anchor east in ECEF
    float4 ecefUp;           // xyz = anchor up in ECEF
    float4 ecefSouth;        // xyz = anchor south in ECEF
    float4 eyeEcefNorm;      // xyz = eye ECEF / planetRadius
    float4 dipoleNorth;      // xyz = geomagnetic dipole north in ECEF
    float4 sunEcef;          // xyz = sun unit dir in ECEF
    float4 ovalParams;       // x = ovalLatRad, y = ovalWidthRad, z = intensity, w = electronEnergyKeV
    float4 chemTime;         // x = oxygenShare, y = nitrogenShare, z = timeSec, w = darkMask
};

[[vk::binding(0, 3)]] ConstantBuffer<AuroraUniforms> uAu : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);

struct FSIn {
    float4 pos : SV_Position;
    float2 ndc : TEXCOORD0;
};

float auroraHash(float2 p) {
    float2 q = frac(p * float2(127.1, 311.7));
    float d = dot(q, q + 34.5);
    return frac((q.x + d) * (q.y + d));
}

float auroraNoisePeriodic(float2 p, float periodX) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    float ix0 = i.x - floor(i.x / periodX) * periodX;
    float ix1 = (i.x + 1.0) - floor((i.x + 1.0) / periodX) * periodX;
    float a = auroraHash(float2(ix0, i.y));
    float b = auroraHash(float2(ix1, i.y));
    float c = auroraHash(float2(ix0, i.y + 1.0));
    float d = auroraHash(float2(ix1, i.y + 1.0));
    return lerp(lerp(a, b, u.x), lerp(c, d, u.x), u.y);
}

float auroraCurtain(float lon, float latNorm, float t) {
    // Periodic longitude coordinates & integer harmonics eliminate the vertical seam at magnetic midnight (lon = +-PI).
    float lon01 = lon * (1.0 / TWO_PI);
    float warp = auroraNoisePeriodic(float2(lon01 * 16.0 + t * 0.06, latNorm * 1.4 - t * 0.03), 16.0) * 1.15;
    float fold1 = sin(latNorm * 5.2 + warp * 3.8 + sin(lon * 4.0 - t * 0.14) * 1.2);
    float ribbon1 = pow(saturate(1.0 - abs(fold1)), 3.4);
    float fold2 = sin(latNorm * 8.5 - warp * 2.9 + cos(lon * 6.0 + t * 0.19) * 1.1);
    float ribbon2 = pow(saturate(1.0 - abs(fold2)), 4.0) * 0.65;
    float rays = 0.55 + 0.45 * auroraNoisePeriodic(float2(lon01 * 240.0 + t * 0.45, latNorm * 3.2 + warp), 240.0);
    float diffuseVeil = 0.16 * (0.65 + 0.35 * warp);
    return (ribbon1 + ribbon2) * rays + diffuseVeil;
}

float2 auroraRaySphere(float3 ro, float3 rd, float radius) {
    float b = dot(ro, rd);
    float c = dot(ro, ro) - radius * radius;
    float disc = b * b - c;
    if (disc < 0.0) return float2(1e9, -1e9);
    float s = sqrt(disc);
    return float2(-b - s, -b + s);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float intensity = uAu.ovalParams.z;
    float darkMask = uAu.chemTime.w;
    if (uSky.sunDiscAndPlain.w > 0.5 || intensity <= 0.01 || darkMask <= 0.002) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    float3 dirEnu = normalize(
        uAu.camForward.xyz
        + uAu.camRightAndLensX.xyz * (i.ndc.x * uAu.camRightAndLensX.w)
        + uAu.camUpAndLensY.xyz * (i.ndc.y * uAu.camUpAndLensY.w));
    float3 rd = normalize(uAu.ecefEast.xyz * dirEnu.x + uAu.ecefUp.xyz * dirEnu.y + uAu.ecefSouth.xyz * dirEnu.z);
    float3 ro = uAu.eyeEcefNorm.xyz;

    // Thermospheric emission shell in normalized planet radii (Earth R = 6371 km): 92 km .. 340 km.
    static const float rInner = 1.0 + 92.0 / 6371.0;
    static const float rOuter = 1.0 + 340.0 / 6371.0;
    static const float rFoot  = 1.0 + 110.0 / 6371.0;

    float2 hitOuter = auroraRaySphere(ro, rd, rOuter);
    if (hitOuter.y <= 0.0) return float4(0.0);
    float2 hitPlanet = auroraRaySphere(ro, rd, 1.0);
    float2 hitInner = auroraRaySphere(ro, rd, rInner);

    float tStart = max(0.0, hitOuter.x);
    float tEnd = hitOuter.y;
    if (hitPlanet.x > 0.0) tEnd = min(tEnd, hitPlanet.x);
    if (length(ro) < rInner) {
        if (hitInner.y <= 0.0) return float4(0.0);
        tStart = max(tStart, hitInner.y);
    }
    if (tEnd <= tStart) return float4(0.0);

    float3 dipoleNorth = normalize(uAu.dipoleNorth.xyz);
    float3 sunEcef = normalize(uAu.sunEcef.xyz);
    float3 rawNoon = sunEcef - dipoleNorth * dot(sunEcef, dipoleNorth);
    float3 noonDir = rawNoon / max(length(rawNoon), 1e-4);
    float3 magEast = normalize(cross(dipoleNorth, noonDir));

    float ovalLat = uAu.ovalParams.x;
    float ovalWidth = max(uAu.ovalParams.y, 0.025);
    float energyKeV = uAu.ovalParams.w;
    float o2 = uAu.chemTime.x;
    float n2 = uAu.chemTime.y;
    float tSec = uAu.chemTime.z;
    float pinkGate = smoothstep(3.2, 7.5, energyKeV);

    float dt = (tEnd - tStart) / 18.0;
    float ign = frac(52.9829189 * frac(dot(i.pos.xy, float2(0.06711056, 0.00583715))));

    float3 accum = float3(0.0);
    for (int step = 0; step < 18; ++step) {
        float t = tStart + (float(step) + ign) * dt;
        float3 p = ro + rd * t;
        float r = length(p);
        float hKm = (r - 1.0) * 6371.0;
        if (hKm < 90.0 || hKm > 345.0) continue;

        float3 u = p / r;
        float sinMag = clamp(dot(u, dipoleNorth), -1.0, 1.0);
        float cosMag = sqrt(max(0.0, 1.0 - sinMag * sinMag));
        float latFoot = acos(clamp(cosMag * sqrt(rFoot / r), 0.0, 1.0));

        float3 horiz = u - dipoleNorth * sinMag;
        float3 hUnit = horiz / max(length(horiz), 1e-4);
        float midnight = -dot(hUnit, noonDir);
        float magLon = atan2(dot(hUnit, magEast), dot(hUnit, noonDir));

        float targetLat = ovalLat - 0.061 * midnight;
        float dLat = (latFoot - targetLat) / ovalWidth;
        if (abs(dLat) > 2.4) continue;
        float ovalEnv = exp(-dLat * dLat);
        float mltGain = 0.35 + 0.95 * saturate(midnight * 0.5 + 0.5);

        float curtain = auroraCurtain(magLon, dLat, tSec);

        // Physical emission altitude profiles modulated by O2/N2 atmospheric chemistry.
        float profPink  = exp(-pow((hKm - 99.0)  / 8.5,  2.0)) * pinkGate * n2;
        float profGreen = exp(-pow((hKm - 128.0) / 34.0, 2.0)) * o2;
        float profBlue  = exp(-pow((hKm - 135.0) / 42.0, 2.0)) * n2 * (0.28 + 0.72 * (1.0 - o2));
        float profRed   = exp(-pow((hKm - 238.0) / 62.0, 2.0)) * (0.22 + 0.78 * o2);

        float3 emitCol = float3(0.96, 0.20, 0.65) * (profPink * 0.95)
                       + float3(0.10, 0.98, 0.42) * (profGreen * 1.15)
                       + float3(0.22, 0.48, 1.00) * (profBlue * 0.75)
                       + float3(0.92, 0.09, 0.14) * (profRed * 0.68);

        float stepWeight = min(dt * 9.5, 0.165);
        accum += emitCol * (ovalEnv * mltGain * curtain * intensity * stepWeight);
    }

    float3 trans = skyTransmittance(uSky, dirEnu);
    return float4(accum * darkMask * trans, 1.0);
}
