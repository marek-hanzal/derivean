// Cohesive 1:1 physically-based 3D volumetric cloud raymarcher (port of marchNode.ts, ~265 lines).
// Cohesive 1:1 3D volumetric cloud raymarcher (64-step spherical shell march, 4-octave Wrenninge/Oz multi-scattering, Beer-Powder, cervanky, 401 lines).
import Common;
import Atmosphere;
import CloudDensity;

struct CloudMarchUniforms {
    CloudSky sky;
    float4 eyeRenderAndHaze; // xyz = eye in render space (m), w = haze extinction (1/m)
    float4 camForwardAndNear;// xyz = camera forward unit vector, w = nearPlane
    float4 screenAndFrame;   // xy = halfRes size, z = frameIndex, w = airSea (m above datum)
    float4 auroraUnder;      // rgb = aurora tint, w = intensity
    float4 cloudFlashPos;    // xyz = lightning bolt pos (render space), w = flash strength
    float4 tornadoVortex;    // xz = vortex render pos, y = phase time, w = signed intensity
    float4 skySide;          // rgb = sunward horizon sky ambient, w = unused
    float4 skyAnti;          // rgb = anti-solar horizon sky ambient, w = unused
    float4 groundAmbient;    // rgb = ground bounce radiance, w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<CloudMarchUniforms> uCloud : register(b0, space3);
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

float cloudLobe(float cosine, float g) {
    float g2 = g * g;
    float d = max(0.004, 1.0 + g2 - 2.0 * g * cosine);
    return (1.0 - g2) / (12.56637 * d * sqrt(d));
}

float cloudPhase(float cosine, float gFwd, float gBroad, float gBack, float backWeight) {
    float fwd = lerp(cloudLobe(cosine, gBroad), cloudLobe(cosine, gFwd), 0.62);
    return lerp(fwd, cloudLobe(cosine, gBack), backWeight);
}

float4 precomputeCloudPhases(float cosine, float ice) {
    float gFwd = lerp(0.84, 0.72, ice);
    float gBroad = lerp(0.36, 0.30, ice);
    float gBack = -0.26;
    float backW = lerp(0.20, 0.09, ice);
    float p0 = cloudPhase(cosine, gFwd, gBroad, gBack, backW);
    float p1 = cloudPhase(cosine, gFwd * 0.52, gBroad * 0.52, gBack * 0.52, backW) * 0.54;
    float p2 = cloudPhase(cosine, gFwd * 0.2704, gBroad * 0.2704, gBack * 0.2704, backW) * 0.2916;
    float p3 = cloudPhase(cosine, gFwd * 0.140608, gBroad * 0.140608, gBack * 0.140608, backW) * 0.157464;
    return float4(p0, p1, p2, p3);
}

float cloudMultiScatterFast(float4 phases, float deepPhase, float powderMix, float shade, float localDepth) {
    float powder = 1.0 - 0.64 * exp(-localDepth * 2.1);
    float powderFactor = lerp(powder, 1.0, powderMix);
    float energy = phases.x * exp(-shade) * powderFactor
                 + phases.y * exp(-shade * 0.48)
                 + phases.z * exp(-shade * 0.2304)
                 + phases.w * exp(-shade * 0.110592);
    return energy + exp(-shade * 0.16) * deepPhase * 0.55;
}

float3 cloudSunAtAltitude(float localSunY, float altM, float3 groundSun, float radius, float eclipse) {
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

float2 rayAltShell(float h0, float dy, float H, float R) {
    float b = (R + h0) * dy;
    float c = (h0 - H) * (2.0 * R + h0 + H);
    float disc = b * b - c;
    if (disc <= 0.0) return float2(-1.0, -1.0);
    float s = sqrt(disc);
    float t0, t1;
    if (b >= 0.0) {
        t0 = -b - s;
        t1 = -c / max(b + s, 1e-4);
    } else {
        float posRoot = -b + s;
        t0 = c / max(posRoot, 1e-4);
        t1 = posRoot;
    }
    return float2(min(t0, t1), max(t0, t1));
}

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    if (uSky.sunDiscAndPlain.w > 0.5) return float4(0.0, 0.0, 0.0, 1.0);

    float3 direction = normalize(input.ray);
    float cosFwd = max(dot(direction, uCloud.camForwardAndNear.xyz), 0.1);
    float viewZ = halfDepthTex.SampleLevel(input.uv, 0.0).r;
    float limit = min(viewZ / cosFwd, 192000.0);

    // High-frequency spatial-temporal white-noise dither (zero diagonal striping even before temporal accumulation).
    float2 px = floor(input.uv * uCloud.screenAndFrame.xy);
    float3 hp = frac(float3(px.x, px.y, uCloud.screenAndFrame.z) * float3(0.1031, 0.1030, 0.0973));
    hp += dot(hp, hp.yzx + 33.33);
    float dither = frac((hp.x + hp.y) * hp.z);

    CloudSky c = uCloud.sky;
    float3 eye = uCloud.eyeRenderAndHaze.xyz;
    float haze = uCloud.eyeRenderAndHaze.w;
    float sphereRadius = uSky.skyGlowAndRadius.w;
    float airSea = uCloud.screenAndFrame.w;
    bool curved = sphereRadius > 1000.0;
    float inv2R = curved ? (0.5 / sphereRadius) : 0.0;
    float eyeAlt = eye.y + c.steerDatum.z;
    float eyeAsl = eyeAlt - airSea;

    float rayLimit = limit;
    if (curved) {
        float2 hitEarth = rayAltShell(eyeAsl, direction.y, -250.0, sphereRadius);
        if (hitEarth.x > 0.0) rayLimit = min(rayLimit, hitEarth.x);
    }

    float3 sun = uSky.sunDirAndEclipse.xyz;
    float solarEclipse = uSky.sunDirAndEclipse.w;
    // uSky.sunLightAndExp.rgb already includes (1 - solarEclipse) from SkyLight::sunLight; never double-darken (DREV-030).
    float3 sunLight = uSky.sunLightAndExp.rgb;
    float3 moon = uSky.moonDirAndIllum.xyz;
    float moonIllum = uSky.moonDirAndIllum.w * smoothstep(-0.02, 0.08, moon.y);
    float3 moonLight = float3(0.10, 0.125, 0.175) * moonIllum;
    float3 skyAmbient = uSky.skyAmbientAndSea.rgb;
    float3 skyDirCol = evalSkyRadiance(uSky, direction);

    float cosSun = dot(direction, sun);
    float cosMoon = dot(direction, moon);
    bool canSunLit = (sun.y > -0.165) && (solarEclipse < 0.995);
    float moonEnergy = moonLight.r + moonLight.g + moonLight.b;
    bool canMoonLit = (moonEnergy > 0.0004) && (moon.y > -0.03);

    float4 sunPhasesW = canSunLit ? precomputeCloudPhases(cosSun, 0.0) : float4(0.0);
    float4 sunPhasesI = canSunLit ? precomputeCloudPhases(cosSun, 1.0) : float4(0.0);
    float sunDeepPhase = 0.045 + 0.14 * pow(max(cosSun, 0.0), 4.0);
    float sunPowderMix = smoothstep(-0.25, 0.45, cosSun);
    float4 moonPhasesW = canMoonLit ? precomputeCloudPhases(cosMoon, 0.0) : float4(0.0);
    float4 moonPhasesI = canMoonLit ? precomputeCloudPhases(cosMoon, 1.0) : float4(0.0);
    float moonDeepPhase = 0.045 + 0.14 * pow(max(cosMoon, 0.0), 4.0);
    float moonPowderMix = smoothstep(-0.25, 0.45, cosMoon);

    float groundLuma = dot(uCloud.groundAmbient.rgb, float3(0.2126, 0.7152, 0.0722));
    float3 cleanGround = lerp(float3(groundLuma), uCloud.groundAmbient.rgb, 0.35);
    float azNightBlend = smoothstep(0.02, -0.04, sun.y) * smoothstep(0.0004, 0.02, moonEnergy);
    float azCos = lerp(cosSun, cosMoon, azNightBlend);
    float3 sideSky = lerp(uCloud.skyAnti.rgb, uCloud.skySide.rgb, azCos * 0.5 + 0.5);
    float3 auGlow = uCloud.auroraUnder.rgb * uCloud.auroraUnder.w;

    float3 scattered = float3(0.0);
    float through = 1.0;

    // 1. 12-step distant volumetric rain/virga curtains below Band 0 (skipped on dry skies).
    if (c.range0.z > 0.0 && c.range0.w > 0.08 && eyeAlt < c.range0.y && rayLimit > 320.0 && direction.y > -0.42) {
        float rainLeave = min(rayLimit, 54000.0);
        float rainCeil = max(c.range0.x + 1400.0, eyeAlt + 2200.0);
        if (curved) {
            float2 hitBase = rayAltShell(eyeAlt, direction.y, rainCeil, sphereRadius);
            if (hitBase.y > 0.0) rainLeave = min(rainLeave, hitBase.y);
        } else if (direction.y > 0.0002) {
            rainLeave = min(rainLeave, (rainCeil - eyeAlt) / direction.y);
        }
        if (rainLeave > 320.0) {
            float rainSunVis = smoothstep(-0.02, 0.08, sun.y) * ((solarEclipse < 0.995) ? 1.0 : 0.0);
            float rainMoonVis = canMoonLit ? (smoothstep(0.015, 0.08, moon.y) * (1.0 - rainSunVis)) : 0.0;
            float rt = 220.0;
            float rStep = max((rainLeave - 220.0) * 0.032, 160.0);
            for (int ri = 0; ri < 12; ++ri) {
                if (through < 0.04 || rt >= rainLeave) break;
                float stepNow = min(rStep, rainLeave - rt);
                float tSample = rt + stepNow * dither;
                rt += stepNow;
                rStep *= 1.24;
                float3 rp = eye + direction * tSample;
                float2 rdxz = rp.xz - eye.xz;
                float3 rpSph = float3(rp.x, rp.y + dot(rdxz, rdxz) * inv2R, rp.z);
                float rAlt = rpSph.y + c.steerDatum.z;
                float2 rCell = cloudCell(c, rpSph);
                float4 rShape = sampleBands(bandsTex, rCell, 0, c.grid.w);
                if (rShape.x < 0.12 || rAlt >= rShape.y + 80.0 || rAlt <= rShape.y - 4500.0) continue;
                float precip = sampleBands(bandsTex, rCell, 1, c.grid.w).w;
                if (precip > 0.08) {
                    float dropH = max(rShape.y - rAlt, 0.0);
                    float belowFrac = saturate(dropH / 3800.0);
                    float2 windSlant = rpSph.xz - c.wind01.xy * (dropH * 0.28);
                    float sA = shapesTex.SampleLevel(float3(windSlant / SMALL_REPEAT_0 + c.drift0.xy, rAlt / 12000.0), 0.0).g;
                    float sB = shapesTex.SampleLevel(float3(windSlant / (SMALL_REPEAT_0 / 3.0) + c.drift0.xy * 3.0, rAlt / 5200.0), 0.0).r;
                    float curtain = lerp(0.55, 1.0, smoothstep(0.22, 0.78, sA * 0.65 + sB * 0.35));
                    float shaft = curtain * smoothstep(0.0, 180.0, dropH + 80.0) * smoothstep(0.08, 0.72, precip) * (1.0 - 0.38 * belowFrac);
                    float rSigma = shaft * 0.00052;
                    if (rSigma > 1e-6) {
                        float rPass = exp(-rSigma * stepNow);
                        float coreDark = lerp(0.60, 0.84, belowFrac);
                        float cShade = 1.0 - 0.90 * smoothstep(0.25, 0.92, rShape.x);
                        float mieBack = (pow(max(cosSun, 0.0), 5.0) * 0.32 + 0.05) * cShade * rainSunVis;
                        float moonBack = (pow(max(cosMoon, 0.0), 4.0) * 0.36 + 0.12) * cShade * rainMoonVis;
                        float rFlashD = length(rp - uCloud.cloudFlashPos.xyz);
                        float rFlash = uCloud.cloudFlashPos.w / (1.0 + pow(rFlashD / 3600.0, 2.0));
                        float3 rLit = lerp(sideSky, skyAmbient, 0.35) * (0.78 * coreDark)
                                    + sunLight * mieBack + moonLight * moonBack
                                    + float3(0.74, 0.86, 1.42) * (rFlash * 0.30);
                        float rAerial = 1.0 - exp(-haze * exp(-max(rAlt - airSea, 0.0) / 8800.0) * tSample);
                        scattered += through * (1.0 - rPass) * lerp(rLit * float3(0.80, 0.84, 0.88), skyDirCol, rAerial);
                        through *= rPass;
                    }
                }
            }
        }
    }

    static const float stepLengths[3] = {55.0, 95.0, 130.0};
    static const float sunSteps[3] = {54.0, 96.0, 150.0};

    // 2. Front-to-back 64-step backtrack-free spherical shell march across all 3 WMO bands.
    for (int k = 0; k < 3; ++k) {
        if (through < 0.01) break;
        int band = (direction.y >= 0.0) ? k : (2 - k);
        float4 range = cloudRange(c, band);
        if (range.z <= 0.0) continue;
        float size = smallRepeat(band);
        float2 wind = cloudWind(c, band);
        float4 drift = cloudDrift(c, band);

        float enter = 0.0;
        float leave = rayLimit;
        if (curved) {
            float2 hitTop = rayAltShell(eyeAlt, direction.y, range.y, sphereRadius);
            if (hitTop.y <= 0.0) continue;
            float2 hitBot = rayAltShell(eyeAlt, direction.y, range.x, sphereRadius);
            if (eyeAlt < range.x) {
                if (hitBot.y <= 0.0) continue;
                enter = max(hitBot.y, 0.0);
                leave = min(hitTop.y, rayLimit);
            } else if (eyeAlt > range.y) {
                if (hitTop.x <= 0.0) continue;
                enter = max(hitTop.x, 0.0);
                leave = min((hitBot.x > 0.0) ? hitBot.x : hitTop.y, rayLimit);
            } else {
                enter = 0.0;
                leave = min((hitBot.x > 0.0) ? min(hitTop.y, hitBot.x) : hitTop.y, rayLimit);
            }
        } else {
            float low = range.x - eyeAlt;
            float high = range.y - eyeAlt;
            if (abs(direction.y) > 0.00002) {
                float a = low / direction.y;
                float b = high / direction.y;
                enter = max(min(a, b), 0.0);
                leave = min(max(a, b), rayLimit);
            } else if (low > 0.0 || high < 0.0) continue;
        }
        if (leave <= enter) continue;

        float t = enter;
        float stride = 1.0;
        int fineSteps = 0;
        for (int stepIdx = 0; stepIdx < 64; ++stepIdx) {
            if (t >= leave || through < 0.025) break;
            float pace = max(stepLengths[band], t * 0.028);
            float stepNow = min(pace * stride, leave - t);
            float tSample = t + dither * stepNow;
            float3 p = eye + direction * tSample;
            float2 dxz = p.xz - eye.xz;
            float3 pSph = float3(p.x, p.y + dot(dxz, dxz) * inv2R, p.z);
            float4 wallDef = deformWallCloud(pSph, uCloud.tornadoVortex, band);
            float3 pSample = wallDef.xyz;
            float mesoDark = wallDef.w;
            float altM = pSample.y + c.steerDatum.z;

            float detailFade = smoothstep(14500.0, 9570.0, tSample);
            float microFade = smoothstep(6000.0, 2800.0, tSample);
            float farFilter = smoothstep(18000.0, 48000.0, tSample);
            float2 found = bandCloudOf(c, bandsTex, shapesTex, detailsTex, levelsTex,
                                       band, range, size, wind, drift, pSample, cloudCell(c, pSample),
                                       detailFade, microFade, farFilter);
            float sigma = found.x * smoothstep(182000.0, 132000.0, tSample);
            if (sigma <= 0.0) {
                t += stepNow;
                if (fineSteps > 0) {
                    --fineSteps;
                    stride = 1.0;
                } else {
                    stride = (sigma < -0.5) ? 3.0 : 1.35;
                }
                continue;
            }
            if (stride > 1.05) {
                fineSteps = int(ceil(stride)) + 1;
                stride = 1.0;
                continue;
            }
            fineSteps = 0;
            stride = 1.0;

            float ice = found.y;
            float altAsl = altM - airSea;
            float height = saturate((altM - range.x) / max(range.y - range.x, 1.0));
            float horizSunShift = curved ? (dot(dxz, sun.xz) / max(sphereRadius, 1.0)) : 0.0;
            float localSunY = sun.y + horizSunShift;
            float3 sunCol = canSunLit ? cloudSunAtAltitude(localSunY, altAsl, sunLight, sphereRadius, solarEclipse) : float3(0.0);
            float sunEnergy = sunCol.r + sunCol.g + sunCol.b;
            bool sunActive = sunEnergy > 0.002;

            float shade = 0.0;
            float localDepth = sigma * stepNow;
            if (sunActive) {
                float reach = sunSteps[band] * 0.55;
                float gone = 0.0;
                float spot = frac(dither * 7.31 + 0.37);
                for (int j = 0; j < 4; ++j) {
                    float sDist = gone + reach * spot;
                    float3 ps = p + sun * sDist;
                    float2 sdxz = ps.xz - eye.xz;
                    float3 psSph = float3(ps.x, ps.y + dot(sdxz, sdxz) * inv2R, ps.z);
                    float sFilter = (j >= 1) ? 1.0 : farFilter;
                    float sDens = max(bandCloudOf(c, bandsTex, shapesTex, detailsTex, levelsTex,
                                                  band, range, size, wind, drift, psSph, cloudCell(c, psSph),
                                                  0.0, 0.0, sFilter).x, 0.0);
                    shade += sDens * reach;
                    if (j == 0) localDepth = max(localDepth, sDens * reach * 1.4);
                    if (shade > 14.0) break;
                    gone += reach;
                    reach *= 2.15;
                }
                if (band < 2) shade += upperBandCast(c, bandsTex, pSph, sun, band);
            }

            float moonFade = 1.0 - smoothstep(0.02, 0.35, sunEnergy);
            float mShade = 0.0;
            bool doMoon = canMoonLit && (moonFade > 0.02);
            if (doMoon) {
                float mReach = sunSteps[band] * 0.85;
                float mGone = 0.0;
                float spot = frac(dither * 5.17 + 0.29);
                for (int m = 0; m < 2; ++m) {
                    float3 pm = p + moon * (mGone + mReach * spot);
                    float2 mdxz = pm.xz - eye.xz;
                    float3 pmSph = float3(pm.x, pm.y + dot(mdxz, mdxz) * inv2R, pm.z);
                    float mFilter = (m >= 1) ? 1.0 : farFilter;
                    mShade += max(bandCloudOf(c, bandsTex, shapesTex, detailsTex, levelsTex,
                                              band, range, size, wind, drift, pmSph, cloudCell(c, pmSph),
                                              0.0, 0.0, mFilter).x, 0.0) * mReach;
                    mGone += mReach;
                    mReach *= 2.4;
                }
                if (band < 2) mShade += upperBandCast(c, bandsTex, pSph, moon, band);
            }

            float sunAoW = smoothstep(0.002, 0.12, sunEnergy);
            float moonAoW = smoothstep(0.0004, 0.03, moonEnergy) * moonFade;
            float ambShade = max(shade * sunAoW, mShade * moonAoW);
            float skyVis = lerp(0.28, 1.0, pow(height, 0.68)) * (0.38 + 0.62 * exp(-ambShade * 0.22));
            float3 domeMix = lerp(sideSky, skyAmbient, smoothstep(0.0, 0.80, height));
            float groundVis = (1.0 - height) * (0.45 + 0.55 * exp(-ambShade * 0.16));
            float auTopVis = smoothstep(0.20, 1.0, height) * exp(-localDepth * 0.65);

            float3 flashLit = float3(0.0);
            if (uCloud.cloudFlashPos.w > 0.01) {
                float dFlash = length(p - uCloud.cloudFlashPos.xyz);
                float flashAtt = uCloud.cloudFlashPos.w / (1.0 + pow(dFlash / 3800.0, 2.0));
                float flashScatter = (1.0 - height * 0.35) * (0.55 + 0.45 * exp(-localDepth * 0.25));
                flashLit = float3(0.74, 0.86, 1.42) * (flashAtt * 0.52 * flashScatter);
            }

            float3 light = (domeMix * skyVis + cleanGround * groundVis * 0.22) * (0.92 * (1.0 - mesoDark))
                         + auGlow * (0.045 * auTopVis) + flashLit;
            if (sunActive) {
                float sunGain = lerp(2.2, 4.2, smoothstep(0.0, 0.14, localSunY));
                float4 sunPhases = lerp(sunPhasesW, sunPhasesI, ice);
                light += sunCol * cloudMultiScatterFast(sunPhases, sunDeepPhase, sunPowderMix, shade, localDepth) * sunGain;
            }
            if (doMoon) {
                float4 moonPhases = lerp(moonPhasesW, moonPhasesI, ice);
                light += moonLight * cloudMultiScatterFast(moonPhases, moonDeepPhase, moonPowderMix, mShade, localDepth) * (1.65 * moonFade);
            }

            float passed = exp(-sigma * stepNow);
            float airK = haze * exp(-max(altAsl, 0.0) / 8800.0);
            float aerial = 1.0 - exp(-airK * tSample);
            scattered += through * (1.0 - passed) * lerp(light, skyDirCol, aerial);
            through *= passed;
            t += stepNow;
        }
    }

    return float4(scattered, saturate(through));
}
