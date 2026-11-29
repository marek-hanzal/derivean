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

// Asymmetric hexagonal-prism minimum-deviation caustic profile (Tape 1994; Greenler 1980):
// sharp inner dark cutoff below thetaMinDeg (minimum deviation) and soft skew-ray outer decay tail.
float iceHaloBand(float angDeg, float thetaMinDeg) {
    float innerEdge = smoothstep(thetaMinDeg - 0.65, thetaMinDeg + 0.08, angDeg);
    float d = max(0.0, angDeg - thetaMinDeg);
    float peak = exp(-pow((angDeg - (thetaMinDeg + 0.16)) / 0.52, 2.0)) * 0.65;
    float tail = exp(-d / 1.45) * 0.62;
    return innerEdge * (peak + tail);
}

// Bravais effective refractive index horizontal minimum-deviation azimuth (rad) for parhelia/sundogs (Tape 1994).
float parhelionAzimuthRad(float sinElev, float nIce) {
    float sin2 = sinElev * sinElev;
    float cos2 = max(1.0 - sin2, 0.05);
    float nEff = sqrt(max(1.0, (nIce * nIce - sin2) / cos2));
    if (nEff >= 1.98) return -1.0;
    return 2.0 * asin(clamp(nEff * 0.5, 0.0, 0.999)) - (PI / 3.0);
}

// Physical 22-deg ice-crystal halo, elevation-shifted Bravais parhelia (sundogs), and upper tangent arc.
float3 evalIceOptics(float3 dir, float3 lightDir, float haloStr, float parhStr, float3 lightCol, bool isLunar) {
    if (haloStr <= 0.004 && parhStr <= 0.004) return float3(0.0);
    float angDeg = acos(clamp(dot(dir, lightDir), -1.0, 1.0)) * (180.0 / PI);
    float3 outCol = float3(0.0);

    // 1. Circular 22-deg halo (n = 1.3078 R / 1.3108 G / 1.3157 B -> 21.62 / 21.92 / 22.40 deg).
    if (haloStr > 0.004 && angDeg > 19.5 && angDeg < 29.0) {
        float3 ring = float3(
            iceHaloBand(angDeg, 21.62),
            iceHaloBand(angDeg, 21.92),
            iceHaloBand(angDeg, 22.40));
        if (isLunar) {
            float lum = dot(ring, float3(0.2126, 0.7152, 0.0722));
            ring = lerp(float3(lum), ring, 0.35);
        }
        outCol += lightCol * ring * (haloStr * (isLunar ? 0.24 : 0.14));
    }

    // 2. Parhelia (sundogs / mock suns) + Upper Tangent Arc from horizontally aligned hexagonal crystals.
    if (!isLunar && parhStr > 0.004 && lightDir.y > -0.02 && lightDir.y < 0.85) {
        float lightHoriz = length(lightDir.xz);
        float dirHoriz = length(dir.xz);
        if (lightHoriz > 0.05 && dirHoriz > 0.05) {
            float cosAz = clamp(dot(dir.xz, lightDir.xz) / (dirHoriz * lightHoriz), -1.0, 1.0);
            float absAz = acos(cosAz); // unsigned horizontal azimuth separation from Sun (rad)
            float dirElev = asin(clamp(dir.y, -1.0, 1.0));
            float sunElev = asin(clamp(lightDir.y, -1.0, 1.0));
            float dElev = dirElev - sunElev;

            // Elevation-dependent Bravais sundogs drifting outward along the parhelic circle.
            float azR = parhelionAzimuthRad(max(lightDir.y, 0.0), 1.3078);
            float azG = parhelionAzimuthRad(max(lightDir.y, 0.0), 1.3108);
            float azB = parhelionAzimuthRad(max(lightDir.y, 0.0), 1.3157);
            if (azR > 0.0 && azB > 0.0) {
                float elevFade = smoothstep(-0.015, 0.04, lightDir.y) * smoothstep(0.84, 0.56, lightDir.y);
                float vertEnv = exp(-pow(dElev / 0.024, 2.0));
                float dR = (absAz - azR) * (180.0 / PI);
                float dG = (absAz - azG) * (180.0 / PI);
                float dB = (absAz - azB) * (180.0 / PI);
                float3 dogCore = float3(
                    smoothstep(-0.9, 0.1, dR) * (exp(-pow(max(0.0, dR) / 1.35, 2.0)) + 0.45 * exp(-max(0.0, dR) / 3.8)),
                    smoothstep(-0.9, 0.1, dG) * (exp(-pow(max(0.0, dG) / 1.45, 2.0)) + 0.45 * exp(-max(0.0, dG) / 3.8)),
                    smoothstep(-0.9, 0.1, dB) * (exp(-pow(max(0.0, dB) / 1.55, 2.0)) + 0.45 * exp(-max(0.0, dB) / 3.8)));
                outCol += lightCol * dogCore * (vertEnv * elevFade * parhStr * 0.52);
            }

            // Upper tangent arc kissing the top of the 22-deg solar halo above the Sun.
            if (absAz < 0.42 && sunElev > 0.03 && sunElev < 0.72) {
                float cuspElev = sunElev + 0.382 + 0.068 * sin(min(absAz * 2.8, PI * 0.5)) * (1.0 - smoothstep(0.08, 0.55, sunElev));
                float dArcDeg = (dirElev - cuspElev) * (180.0 / PI);
                float azWeight = exp(-pow(absAz / 0.16, 2.0));
                float3 arc = float3(
                    smoothstep(-0.6, 0.1, dArcDeg + 0.25) * exp(-max(0.0, dArcDeg + 0.25) / 1.15),
                    smoothstep(-0.6, 0.1, dArcDeg) * exp(-max(0.0, dArcDeg) / 1.20),
                    smoothstep(-0.6, 0.1, dArcDeg - 0.35) * exp(-max(0.0, dArcDeg - 0.35) / 1.25));
                float arcGate = smoothstep(0.03, 0.14, sunElev) * smoothstep(0.72, 0.48, sunElev);
                outCol += lightCol * arc * (azWeight * arcGate * parhStr * 0.22);
            }
        }
    }
    return outCol;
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

    // 1b. Physical 22-deg solar/lunar ice-crystal halos, Bravais parhelia (sundogs), and upper tangent arc (Tape 1994).
    float haloStr = uSky.j2000X.w;
    float parhStr = uSky.j2000Y.w;
    if ((haloStr > 0.004 || parhStr > 0.004) && aboveEarth > 0.001) {
        if (sun.y > -0.02 && sunVis > 0.02) {
            // uSky.sunLightAndExp.rgb already includes linear (1 - eclipseCov) attenuation from SkyLight.cpp.
            float3 sunHaloCol = uSky.sunLightAndExp.rgb * (0.45 + 0.55 * smoothstep(-0.01, 0.14, sun.y));
            col += evalIceOptics(dir, sun, haloStr, parhStr, sunHaloCol, false) * aboveEarth;
        } else if (sun.y <= -0.02 && moon.y > 0.04 && uSky.moonDirAndIllum.w > 0.30) {
            float mPhase = pow(saturate(uSky.moonDirAndIllum.w), 1.35) * (1.0 - uSky.moonSunwardAndUmbra.w * 0.92);
            float mNight = smoothstep(-0.02, -0.09, sun.y) * smoothstep(0.04, 0.18, moon.y);
            float3 moonHaloCol = float3(0.11, 0.13, 0.17) * (mPhase * mNight) * trans;
            col += evalIceOptics(dir, moon, haloStr, 0.0, moonHaloCol, true) * aboveEarth;
        }
    }

    // 2. Real Moon disc with sunlit phase, Mare albedo texture, earthshine, and blood-red lunar eclipse umbra (DREV-048).
    float moonAbove = smoothstep(sinDip - moonRad - 0.015, sinDip + 0.004, dir.y);
    if (angMoon < moonRad * 1.15 && moonAbove > 0.001) {
        float mMask = smoothstep(moonRad * 1.04, moonRad * 0.92, angMoon);
        // Orient Moon disc via celestial north (j2000Z) so zenith transits in the tropics never snap roll angle.
        float3 refUp = uSky.j2000Z.xyz;
        float3 rawRight = cross(refUp, moon);
        float3 mRight = (dot(rawRight, rawRight) > 1e-6) ? normalize(rawRight) : normalize(cross(float3(1.0, 0.0, 0.0), moon));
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

    return float4(col, 1.0);
}
