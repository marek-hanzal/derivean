module Atmosphere;

import Common;
import Volcano;

// Shared atmospheric & celestial uniform block consumed by Sky, Terrain, Water, Clouds, and Compose passes.
public struct SkyUniforms {
    public float4 sunDirAndEclipse;    // xyz = apparent sun unit dir (ENU), w = solarEclipse [0..1]
    public float4 moonDirAndIllum;     // xyz = moon unit dir (ENU), w = moonIllumination [0..1]
    public float4 moonSunwardAndUmbra; // xyz = moonSunward, w = lunarEclipseUmbra
    public float4 sunLightAndExp;      // rgb = direct sun irradiance, w = exposure
    public float4 sunDiscAndPlain;     // rgb = sun disc radiance, w = plain mode [0/1]
    public float4 skyZenithAndScale;   // rgb = zenith radiance, w = atmosphereScale exp(-h/H)
    public float4 skyHorizonAndAlt;    // rgb = horizon radiance, w = eyeAltitude m
    public float4 skyGlowAndRadius;    // rgb = solar-horizon glow, w = sphereRadius m
    public float4 skyAmbientAndSea;    // rgb = hemisphere irradiance E, w = seaLevel m
    public float4 skySideAndTime;      // rgb = solar-side hemisphere E, w = elapsed time s
    public float4 skyAntiAndBright;    // rgb = anti-solar hemisphere E, w = skyBrightness
    public float4 groundLightAndVeil;  // rgb = ground bounce E, w = cloud veil [0..1]
    public float4 airClean;            // rgb = Rayleigh sigma (1/m), w = scaleHeight H_R (m)
    public float4 airHaze;             // x = haze/thickness (1/m), y = top (m), z = veil optical depth, w = viewDistance
    public float4 airHazeSpectrum;     // rgb = haze spectrum, w = moonAngularRadius (rad)
    public float4 airVeilColor;        // rgb = overcast veil radiance, w = moonUmbraPenumbra
    public float4 j2000X;              // xyz = J2000 +X in ENU, w = 22-deg ice halo optical weight [0..1]
    public float4 j2000Y;              // xyz = J2000 +Y in ENU, w = parhelia/tangent-arc plate weight [0..1]
    public float4 j2000Z;              // xyz = J2000 +Z in ENU
    public float4 auroraParams;        // rgb = aurora dipole/tint, w = local aurora intensity
    public float4 flashOrigin;         // xyz = flashlight render pos, w = range
    public float4 flashDir;            // xyz = flashlight dir, w = power
    public float4 flashCone;           // x = innerCos, y = outerCos, z = refDist, w = unused
    public VolcanoGpu volcano;
    public float4 meltPlace;
    public float4 meltShape;
    public float4 lavaLightPosition[8];
    public float4 lavaLightRadiance[8];
    public float4 lavaLightMeta;
};

public float rawAirMass(float3 dir) {
    float sinAlt = max(dir.y, 0.015);
    float deg = asin(clamp(sinAlt, 0.0, 1.0)) * (180.0 / PI);
    return 1.0 / (sinAlt + 0.50572 * pow(deg + 6.07995, -1.6364));
}

// Dual-scale atmospheric transmittance for stars, Milky Way, Moon, and Sun disc.
public float3 skyTransmittance(SkyUniforms sky, float3 dir) {
    float mRaw = rawAirMass(dir);
    float mRay = mRaw * sky.skyZenithAndScale.w;
    float h = max(sky.skyHorizonAndAlt.w, 0.0);
    float mHaze = mRaw * exp(-h / 1800.0);

    float3 tauR = sky.airClean.xyz * sky.airClean.w;
    float3 tauHaze = sky.airHazeSpectrum.xyz * (sky.airHaze.x * sky.airHaze.y + sky.airHaze.z);
    float3 tauO3 = float3(0.022, 0.036, 0.002);

    float r = max(sky.skyGlowAndRadius.w, 1.0);
    float rEye = r + h;
    float dyDown = min(dir.y, 0.0);
    float hMin = rEye * sqrt(max(0.0, 1.0 - dyDown * dyDown)) - r;
    float limb = (sky.skyGlowAndRadius.w > 1000.0 && h > 1000.0 && dir.y < 0.0)
        ? exp(-max(hMin, 0.0) / 8400.0) * 6.5 : 0.0;

    return exp(-((tauR + tauO3) * (mRay + limb) + tauHaze * mHaze));
}

// Physically-based clear sky dome radiance (Rayleigh + Mie + Belt of Venus + Earth's shadow + Moon dome + orbital limb).
public float3 evalSkyRadiance(SkyUniforms sky, float3 dir) {
    float atm = sky.skyZenithAndScale.w;
    float h = max(sky.skyHorizonAndAlt.w, 0.0);
    float hazeScale = exp(-h / 1800.0);
    float hazeLoad = clamp(sky.airHaze.x * 2200.0 + sky.airHaze.z, 0.0, 1.2);
    float up = max(dir.y, 0.0);
    float3 sun = sky.sunDirAndEclipse.xyz;
    float toSun = dot(dir, sun);

    float rayleighMix = 1.0 - exp(-up * 3.6);
    float3 baseDome = lerp(sky.skyHorizonAndAlt.rgb, sky.skyZenithAndScale.rgb, rayleighMix);

    float g = 0.76;
    float g2 = g * g;
    float hg = ((1.0 - g2) / pow(max(0.03, 1.0 + g2 - 2.0 * g * toSun), 1.5)) * 0.075;
    float horizonBand = exp(-up * 6.5) * pow(max(toSun * 0.5 + 0.5, 0.0), 2.5);

    // Belt of Venus & Earth's shadow anti-solar twilight arch (Minnaert 1954): rises geometrically at ~2x solar
    // depression in clear sky during civil twilight, suppressed under heavy cloud veil or total solar eclipse.
    float notEclipsedSky = 1.0 - sky.sunDirAndEclipse.w;
    float clearTwilight = saturate(1.0 - sky.groundLightAndVeil.w * 1.45) * notEclipsedSky;
    float civilTwilight = smoothstep(-0.105, -0.012, sun.y) * smoothstep(0.045, -0.004, sun.y) * clearTwilight;
    float antiSun = pow(max(-toSun, 0.0), 1.35);
    float shadowTop = clamp(-sun.y * 2.0 + 0.018, 0.015, 0.19);
    float earthShadow = smoothstep(shadowTop + 0.055, shadowTop - 0.028, up) * antiSun * civilTwilight;
    float venusArch = exp(-pow((up - (shadowTop + 0.052)) / 0.095, 2.0)) * antiSun * civilTwilight;
    float horizonLum = max(sky.skyHorizonAndAlt.r, max(sky.skyHorizonAndAlt.g, sky.skyHorizonAndAlt.b));
    float3 shadowTint = lerp(baseDome * 0.42, float3(0.032, 0.048, 0.088) * max(horizonLum, 0.08), 0.35);

    float3 solarDome = lerp(baseDome, shadowTint, earthShadow * 0.72)
        + float3(0.96, 0.46, 0.56) * (horizonLum * venusArch * 0.36)
        + sky.skyGlowAndRadius.rgb * (horizonBand * 0.58)
        + sky.skyGlowAndRadius.rgb * (hg * 0.45 * smoothstep(-0.08, 0.05, sun.y));

    // Moonlit Rayleigh + Mie night dome (suppressed under overcast cloud decks).
    float moonIllum = sky.moonDirAndIllum.w;
    float moonUmbra = sky.moonSunwardAndUmbra.w;
    float moonPhase = pow(max(moonIllum, 0.0), 1.35) * (1.0 - moonUmbra * 0.92);
    float moonElev = smoothstep(0.0, 0.22, sky.moonDirAndIllum.y);
    float nightGate = smoothstep(0.02, -0.09, sun.y);
    float moonSkyClear = saturate(1.0 - sky.groundLightAndVeil.w * 1.45);
    float toMoon = dot(dir, sky.moonDirAndIllum.xyz);
    float moonRayPhase = 0.75 * (1.0 + toMoon * toMoon);
    float moonMieWide = exp(-max(0.0, 1.0 - toMoon) * 9.0) * 0.45 + exp(-max(0.0, 1.0 - toMoon) * 2.2) * 0.18;
    float moonHazeGain = 1.0 + hazeLoad * hazeScale * 2.4;
    float3 moonDomeColor = lerp(float3(0.015, 0.026, 0.048), float3(0.0045, 0.0095, 0.023), rayleighMix);
    float3 moonDome = moonDomeColor * (moonRayPhase * 0.65 + moonMieWide * moonHazeGain) * (moonPhase * moonElev * nightGate * moonSkyClear);

    // Mesospheric 90 km airglow (van Rhijn horizon band).
    float vanRhijn = exp(-up * 7.5) * 0.75 + 0.25;
    float3 airglowGround = float3(0.0014, 0.0032, 0.0024) * (vanRhijn * nightGate * smoothstep(75000.0, 12000.0, h));

    // Spherical planetary limb when flying high in stratosphere / orbit.
    float r = max(sky.skyGlowAndRadius.w, 1.0);
    float rEye = r + h;
    float sinDip = (sky.skyGlowAndRadius.w > 0.0) ? -sqrt(h * (2.0 * r + h)) / rEye : -0.02;
    float aboveEarth = smoothstep(sinDip - 0.006, sinDip + 0.006, dir.y);
    float dyDown = min(dir.y, 0.0);
    float tTang = -rEye * dyDown;
    float hMin = rEye * sqrt(max(0.0, 1.0 - dyDown * dyDown)) - r;
    float3 limbN = normalize(float3(dir.x * tTang, rEye + dir.y * tTang, dir.z * tTang));
    float limbSun = dot(limbN, sun);
    float notEclipsed = 1.0 - sky.sunDirAndEclipse.w;
    float limbDay = smoothstep(-0.14, 0.22, limbSun) * notEclipsed;
    float limbTwilight = exp(-pow((limbSun + 0.01) / 0.085, 2.0)) * notEclipsed;

    float highAlt = smoothstep(2500.0, 18000.0, h) * (sky.skyGlowAndRadius.w > 1000.0 ? 1.0 : 0.0);
    float limbRayDens = exp(-max(hMin, 0.0) / 8400.0);
    float limbUpperDens = exp(-max(hMin, 0.0) / 14500.0);
    float3 limbBlue = lerp(float3(0.06, 0.24, 0.85), float3(0.55, 0.78, 1.0), limbRayDens);
    float3 limbSunset = float3(1.15, 0.34, 0.06) * (limbTwilight * limbRayDens);
    float3 limbSunSide = limbBlue * (limbUpperDens * limbDay * 1.35) + limbSunset;
    float airglowShell = exp(-pow((hMin - 90000.0) / 15000.0, 2.0)) * smoothstep(0.08, -0.14, limbSun);
    float3 limbNight = float3(0.012, 0.055, 0.036) * (airglowShell * 1.8)
        + float3(0.016, 0.038, 0.085) * (limbRayDens * moonPhase * smoothstep(-0.05, 0.2, dot(limbN, sky.moonDirAndIllum.xyz)));
    float3 limbGlow = (limbSunSide + limbNight) * (highAlt * smoothstep(0.03, -0.015, dir.y) * aboveEarth);

    return (solarDome + moonDome) * atm + airglowGround * aboveEarth + limbGlow;
}

// Physical aerial perspective along a ray of length `dist` metres from eye in direction `dir`.
public float3 airFade(SkyUniforms sky, float3 radiance, float3 dir, float dist) {
    if (sky.sunDiscAndPlain.w > 0.5) {
        float fade = smoothstep(sky.airHaze.w * 0.82, sky.airHaze.w, dist);
        return lerp(radiance, float3(0.58, 0.62, 0.68), fade);
    }
    float h = max(sky.skyHorizonAndAlt.w, 0.0);
    float rayK = exp(-h / sky.airClean.w);
    float hazeK = exp(-h / 1800.0);
    float3 tau = sky.airClean.xyz * (rayK * dist)
        + sky.airHazeSpectrum.xyz * (sky.airHaze.x * hazeK * dist);
    float3 pass = exp(-tau);
    float farBlend = smoothstep(sky.airHaze.w * 0.80, sky.airHaze.w, dist);
    float3 skyCol = evalSkyRadiance(sky, normalize(float3(dir.x, max(dir.y, 0.0), dir.z)));
    skyCol = lerp(skyCol, sky.airVeilColor.rgb, sky.groundLightAndVeil.w * 0.65);
    float3 outCol = radiance * pass + skyCol * (1.0 - pass);
    return lerp(outCol, skyCol, farBlend);
}

// Flat/land-normal face lighting with directional hemisphere sky, bounce, and direct Sun/Moon.
public float3 evalFaceLight(SkyUniforms sky, float3 n, float open, float lit) {
    float3 sun = sky.sunDirAndEclipse.xyz;
    float ndl = max(dot(n, sun), 0.0);
    float up = clamp(n.y * 0.5 + 0.5, 0.0, 1.0);
    float sideW = dot(n.xz, normalize(sun.xz + float2(1e-5, 0.0))) * 0.5 + 0.5;
    float3 horizSky = lerp(sky.skyAntiAndBright.rgb, sky.skySideAndTime.rgb, sideW);
    float3 skyHem = lerp(horizSky, sky.skyAmbientAndSea.rgb, smoothstep(0.0, 0.85, max(n.y, 0.0)));
    float3 ambient = (skyHem * up + sky.groundLightAndVeil.rgb * (1.0 - up)) * open;
    return ambient + sky.sunLightAndExp.rgb * (ndl * lit);
}

// Handheld flashlight irradiance (off / pocket LED / searchlight / overdrive flood).
public float3 evalFlashlight(SkyUniforms sky, float3 worldPos, float3 n) {
    float power = sky.flashDir.w;
    if (power <= 0.001) return float3(0.0);
    float3 toSurf = worldPos - sky.flashOrigin.xyz;
    float dist = length(toSurf);
    if (dist <= 0.01 || dist >= sky.flashOrigin.w) return float3(0.0);
    float3 dir = toSurf / dist;
    float cosAng = dot(dir, sky.flashDir.xyz);
    float spot = smoothstep(sky.flashCone.y, sky.flashCone.x, cosAng);
    float rangeFade = 1.0 - smoothstep(sky.flashOrigin.w * 0.72, sky.flashOrigin.w, dist);
    float ndl = max(dot(n, -dir), 0.0);
    float atten = 1.0 / (1.0 + pow(dist / max(sky.flashCone.z, 1.0), 2.0));
    return float3(1.0, 0.96, 0.88) * (power * spot * rangeFade * ndl * atten);
}

// Shared cloud and ash illumination above the observer’s local horizon.
public float3 cloudSunAtAltitude(float localSunY, float altM, float3 groundSun, float radius, float eclipse) {
    if (localSunY >= 0.14) return groundSun;
    float rSafe = max(radius, 1.0);
    float dip = (radius > 1000.0) ? -sqrt(2.0 * max(altM, 0.0) / rSafe) : 0.0;
    float cloudElev = localSunY - dip;
    float earthLit = smoothstep(-0.013, 0.030, cloudElev);
    if (earthLit <= 0.001) return float3(0.0);

    float densAlt = exp(-max(altM, 0.0) / 8400.0);
    float mTang = (1.0 / (max(cloudElev, 0.0) + 0.026)) * (0.42 + 0.58 * densAlt);
    float3 tau = float3(0.068, 0.255, 0.62) * (mTang * 0.36);
    float chappuisRose = smoothstep(0.038, -0.002, cloudElev) * smoothstep(2500.0, 8500.0, altM);
    float riseGain = lerp(0.055, 0.68, pow(smoothstep(-0.012, 0.095, cloudElev), 1.35));
    float3 baseBeam = exp(-tau) * float3(1.05, 0.78, 0.62) + float3(0.065, 0.006, 0.038) * chappuisRose;
    float3 twiCol = baseBeam * earthLit * riseGain * (1.0 - eclipse * 0.98);
    return lerp(twiCol, groundSun, smoothstep(0.022, 0.14, localSunY));
}
