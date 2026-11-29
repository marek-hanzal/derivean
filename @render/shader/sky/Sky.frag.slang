import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D milkyWayTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D moonTex : register(t1, space2) : register(s1, space2);

struct VSOut {
    float4 pos : SV_Position;
    float3 ray : TEXCOORD0;
};

// Galactic-frame conversion from J2000 equatorial unit vector (IAU 1958 / Hipparcos).
float3 j2000ToGalactic(float3 eq) {
    float gx = -0.05487556 * eq.x - 0.87343709 * eq.y - 0.48383502 * eq.z;
    float gy =  0.49410943 * eq.x - 0.44482963 * eq.y + 0.74698224 * eq.z;
    float gz = -0.86766615 * eq.x - 0.19807637 * eq.y + 0.45598378 * eq.z;
    return float3(gx, gy, gz);
}

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target {
    float3 dir = normalize(i.ray);
    if (uSky.sunDiscAndPlain.w > 0.5) {
        return float4(float3(0.58, 0.62, 0.68), 1.0);
    }

    float3 col = evalSkyRadiance(uSky, dir);
    float3 trans = skyTransmittance(uSky, dir);
    float r = max(uSky.skyGlowAndRadius.w, 1.0);
    float h = max(uSky.skyHorizonAndAlt.w, 0.0);
    float sinDip = (uSky.skyGlowAndRadius.w > 0.0) ? -sqrt(h * (2.0 * r + h)) / (r + h) : -0.02;
    float aboveEarth = smoothstep(sinDip - 0.008, sinDip + 0.006, dir.y);

    // 1. Solar disc + limb darkening + geometric Moon silhouette during partial/total eclipse + totality corona (DREV-030).
    float3 sun = uSky.sunDirAndEclipse.xyz;
    float3 moon = uSky.moonDirAndIllum.xyz;
    float moonRad = max(uSky.airHazeSpectrum.w, 0.0044);
    float cosSun = dot(dir, sun);
    float angSun = acos(clamp(cosSun, -1.0, 1.0));
    float sunRad = 0.00465;
    float discMask = smoothstep(sunRad * 1.06, sunRad * 0.86, angSun);
    float limbU = clamp(angSun / sunRad, 0.0, 1.0);
    float limbDark = 0.42 + 0.58 * sqrt(max(0.0, 1.0 - limbU * limbU));
    float innerAureole = exp(-angSun * 42.0) * 0.55;
    float sunsetCrimson = exp(-angSun * 14.0) * 0.18 * smoothstep(0.14, 0.0, sun.y) * smoothstep(-0.04, 0.01, sun.y);
    float eclipseCov = uSky.sunDirAndEclipse.w;
    float angMoon = acos(clamp(dot(dir, moon), -1.0, 1.0));
    float moonOcc = (eclipseCov > 0.0005) ? smoothstep(moonRad * 0.96, moonRad * 1.03, angMoon) : 1.0;
    float totality = smoothstep(0.92, 0.995, eclipseCov);
    float corona = exp(-max(0.0, 1.0 - cosSun) * 2200.0) * totality;
    float sunVis = 1.0 - eclipseCov;
    col += uSky.sunDiscAndPlain.rgb * (discMask * limbDark * 12.0 * moonOcc + (innerAureole + sunsetCrimson) * sunVis) * aboveEarth;
    col += float3(0.92, 0.95, 1.0) * (corona * 1.8 * aboveEarth);

    // 2. Real Moon disc with sunlit phase, Mare albedo texture, earthshine, and blood-red lunar eclipse umbra (DREV-048).
    float moonAbove = smoothstep(sinDip - moonRad - 0.015, sinDip + 0.004, dir.y);
    if (angMoon < moonRad * 1.15 && moonAbove > 0.001) {
        float mMask = smoothstep(moonRad * 1.04, moonRad * 0.92, angMoon);
        float3 refUp = abs(moon.y) < 0.9 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
        float3 mRight = normalize(cross(refUp, moon));
        float3 mUp = cross(moon, mRight);
        float2 local2 = float2(dot(dir - moon, mRight), dot(dir - moon, mUp)) / moonRad;
        float r2 = dot(local2, local2);
        if (r2 <= 1.05) {
            float zSph = sqrt(max(0.0, 1.0 - min(r2, 1.0)));
            float3 nSph = normalize(mRight * local2.x + mUp * local2.y - moon * zSph);
            float2 mUv = float2(atan2(local2.x, zSph) / TWO_PI + 0.5, asin(clamp(local2.y, -1.0, 1.0)) / PI + 0.5);
            float3 albedo = moonTex.Sample(mUv).rgb;
            float ndl = max(dot(nSph, uSky.moonSunwardAndUmbra.xyz), 0.0);
            float umbra = uSky.moonSunwardAndUmbra.w;
            float3 sunCol = lerp(float3(1.0, 0.96, 0.90), float3(0.42, 0.08, 0.03), umbra);
            float3 earthshine = float3(0.012, 0.016, 0.024) * (1.0 - ndl);
            float3 moonCol = albedo * (sunCol * (ndl * 0.95) + earthshine) * trans;
            col = lerp(col, col + moonCol * 1.6, mMask * moonAbove);
        }
    }

    // 3. 8K Gaia DR2 Milky Way (J2000 oriented, scotopic human-eye calibration + Full Moon / haze suppression).
    float moonWash = pow(max(uSky.moonDirAndIllum.w, 0.0), 1.2) * smoothstep(-0.02, 0.25, uSky.moonDirAndIllum.y) * (1.0 - uSky.moonSunwardAndUmbra.w * 0.9);
    float skyFade = smoothstep(0.08, 0.002, uSky.skyAntiAndBright.w * uSky.skyZenithAndScale.w) * (1.0 - moonWash * 0.72);
    if (skyFade > 0.005 && aboveEarth > 0.001) {
        // Transform ENU view ray into J2000 equatorial frame via transpose of (j2000X, j2000Y, j2000Z).
        float3 eq = float3(dot(dir, uSky.j2000X.xyz), dot(dir, uSky.j2000Y.xyz), dot(dir, uSky.j2000Z.xyz));
        float3 gal = j2000ToGalactic(normalize(eq));
        float lon = atan2(gal.y, gal.x);
        float lat = asin(clamp(gal.z, -1.0, 1.0));
        float2 mwUv = float2(frac(0.5 - lon / TWO_PI), 0.5 - lat / PI);
        float3 mw = milkyWayTex.Sample(mwUv).rgb;
        float mwLum = dot(mw, float3(0.2126, 0.7152, 0.0722));
        // Scotopic desaturation + physical surface brightness (visible ribbon, never overpowers night terrain!).
        float3 mwScotopic = lerp(float3(mwLum), mw, 0.48) * float3(0.86, 0.92, 1.06);
        col += mwScotopic * trans * (0.095 * skyFade * aboveEarth);
    }

    // 4. Polar Aurora ribbons (green OI 557.7 nm + crimson/violet N2 upper fringe).
    float auInt = uSky.auroraParams.w;
    if (auInt > 0.02 && dir.y > 0.02 && skyFade > 0.02) {
        float2 az = dir.xz / (dir.y + 0.25);
        float t = uSky.skySideAndTime.w * 0.18;
        float wave = sin(az.x * 2.4 + t + sin(az.y * 1.9 - t * 0.7) * 1.6);
        float curtain = exp(-pow(wave, 2.0) * 6.0) * smoothstep(0.02, 0.22, dir.y) * smoothstep(0.92, 0.28, dir.y);
        float shimmer = 0.65 + 0.35 * sin(az.x * 9.0 - t * 2.4 + az.y * 4.0);
        float3 auCol = lerp(float3(0.08, 0.92, 0.44), float3(0.55, 0.18, 0.85), smoothstep(0.22, 0.65, dir.y));
        col += auCol * (curtain * shimmer * auInt * 0.14 * skyFade);
    }

    return float4(col, 1.0);
}
