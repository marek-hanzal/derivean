// Cohesive 1:1 Slang ocean/river/estuary surface shader (~262 lines):
// Per-pixel JONSWAP/swell Gerstner + Snell coastal refraction + Iribarren surf + dual-phase flow-mapped Seascape
// wind waves + Burgers-Rankine vortex funnels + raindrop ripples, Cox-Munk anisotropic microfacet roughness,
// estuarine plume Beer-Lambert optics, Snell-refracted seabed + caustics, Voronoi foam, and underwater Snell's Window.
import Common;
import Atmosphere;
import CubeFace;
import WaterWaves;

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;
    float4 shadowParams;
    float4 cloudPlace0;
    float4 cloudPlace1;
    float4 cloudBeyond;
    float4 snowPlace;
    float4 snowGrid;
    float4 shoreGrid;
    float4 shoreWave;
};

[[vk::binding(0, 3)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<WaveUniforms> uWave : register(b2, space3);
[[vk::binding(3, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b3, space3);

[[vk::binding(0, 2)]] Sampler2D bedColorTex       : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D bedDepthTex       : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D shadowMap0        : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D shadowMap1        : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D shadowMap2        : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D shadowMap3        : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D cloudShadow0      : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D cloudShadow1      : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray waterFlowTex : register(t8, space2) : register(s8, space2);

float sampleWaterCascade(Sampler2D smap, float4 lightClip) {
    float3 ndc = lightClip.xyz / max(abs(lightClip.w), 1e-6);
    float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.002 || uv.x > 0.998 || uv.y < 0.002 || uv.y > 0.998 || ndc.z <= 0.0 || ndc.z >= 1.0) return 1.0;
    float d = smap.SampleLevel(uv, 0.0).r;
    return (ndc.z <= d + uShadow.shadowParams.y) ? 1.0 : 0.0;
}

float evalWaterSunShadow(float3 renderPos, float range) {
    if (uShadow.shadowParams.z < 0.5) return 1.0;
    float drop = horizonDropFrom(renderPos.xz, uCube.eyeAndRadius.xz, uCube.eyeAndRadius.w);
    float4 p4 = float4(renderPos.x, renderPos.y - drop + 0.08, renderPos.z, 1.0);
    if (range < uShadow.cascadeSplits.x) return sampleWaterCascade(shadowMap0, mul(uShadow.lightViewProj[0], p4));
    if (range < uShadow.cascadeSplits.y) return sampleWaterCascade(shadowMap1, mul(uShadow.lightViewProj[1], p4));
    if (range < uShadow.cascadeSplits.z) return sampleWaterCascade(shadowMap2, mul(uShadow.lightViewProj[2], p4));
    if (range < uShadow.cascadeSplits.w) return sampleWaterCascade(shadowMap3, mul(uShadow.lightViewProj[3], p4));
    return 1.0;
}

float evalWaterCloudShadow(float3 renderPos, float3 lightDir, float fallbackTrans) {
    if (lightDir.y <= 0.005 || uShadow.cloudPlace1.z <= 0.0) return fallbackTrans;
    float invY = max(lightDir.y, 0.12);
    float4 p0 = uShadow.cloudPlace0;
    float2 foot0 = renderPos.xz - lightDir.xz * ((renderPos.y - p0.w) / invY);
    float2 at0 = (foot0 - p0.xy) / max(p0.z, 1.0) + 0.5;
    float2 edge0 = min(at0, 1.0 - at0);
    float nearHeld = smoothstep(0.0, 0.06, min(edge0.x, edge0.y)) * ((p0.z > 0.0) ? 1.0 : 0.0);
    float nearLit = (nearHeld > 0.001) ? cloudShadow0.SampleLevel(at0, 0.0).r : fallbackTrans;
    float farMix = fallbackTrans;
    if (nearHeld < 0.999) {
        float4 p1 = uShadow.cloudPlace1;
        float2 foot1 = renderPos.xz - lightDir.xz * ((renderPos.y - p1.w) / invY);
        float2 at1 = (foot1 - p1.xy) / max(p1.z, 1.0) + 0.5;
        float2 edge1 = min(at1, 1.0 - at1);
        float farHeld = smoothstep(0.0, 0.06, min(edge1.x, edge1.y)) * ((p1.z > 0.0) ? 1.0 : 0.0);
        if (farHeld > 0.001) farMix = lerp(fallbackTrans, cloudShadow1.SampleLevel(at1, 0.0).r, farHeld);
    }
    return lerp(farMix, nearLit, nearHeld);
}

struct FSIn {
    float4 svPos      : SV_Position;
    float3 worldPos   : TEXCOORD0;
    float3 geomNormal : TEXCOORD1;
    float2 baseYDrop  : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
    float2 baseXZ     : TEXCOORD4;
};

[shader("fragment")]
float4 fsMain(FSIn i, bool isFrontFace : SV_IsFrontFace) : SV_Target0 {
    uint lvl = min(faceLevel(i.faceZW), MAX_CUBE_LEVELS - 1u);
    LevelRow row = uCube.levels[lvl];
    float edge = row.ownMinAndEdge.w;
    float yEdge = row.innerMaxAndYEdge.w;
    // Clip LOD rings against undisplaced XZ so horizontal Gerstner displacement never opens seams between rings.
    float3 inside = float3(i.baseXZ.x, i.worldPos.y, i.baseXZ.y) - normalize(i.geomNormal) * float3(edge, yEdge, edge) * 0.01;

    if (uCube.scaleAndClip.z > 0.5) {
        bool outOwn = any(inside < (row.ownMinAndEdge.xyz - row.ownMaxAndPad.w)) ||
                      any(inside > (row.ownMaxAndPad.xyz + row.ownMaxAndPad.w));
        bool inInner = all(inside >= row.innerMinAndZero.xyz) && all(inside <= row.innerMaxAndYEdge.xyz);
        if (outOwn || inInner) discard;
    }

    float3 fromEye = i.worldPos - uCube.eyeAndRadius.xyz;
    float range = max(length(fromEye), 1e-4);
    float3 viewRay = fromEye / range;
    float3 toEye = -viewRay;
    float3 worldPosAbs = i.worldPos + uWave.origin.xyz;

    // Curved screen ray matching rasterized curved bedDepth (prevents spherical curvature drop from zeroing distant depth).
    float3 curvedPos = float3(i.worldPos.x, i.worldPos.y - i.baseYDrop.y, i.worldPos.z);
    float3 fromEyeCurved = curvedPos - uCube.eyeAndRadius.xyz;
    float curvedRange = max(length(fromEyeCurved), 1e-4);
    float3 screenRay = fromEyeCurved / curvedRange;

    // Evaluate anisotropic pixel footprint & Cox-Munk microfacet roughness once in uniform control flow.
    float foot = clamp(max(length(ddx(worldPosAbs.xz)), length(ddy(worldPosAbs.xz))), 0.005, 500.0);
    float microRough = evalWaveMicroRoughness(foot, uWave.meta.z);

    // Reconstruct exact seabed depth & world position from reversed-Z bedDepth snapshot along the curved screen ray.
    float2 screenUv = clamp(i.svPos.xy * uWave.screenInv.xy, float2(0.001), float2(0.999));
    float rawBed = bedDepthTex.SampleLevel(screenUv, 0.0).r;
    float cosFwd = max(dot(screenRay, uWave.camFwdNear.xyz), 0.05);
    float bedDist = (rawBed > 1e-9) ? ((uWave.camFwdNear.w / rawBed) / cosFwd) : 2000.0;
    float3 floorRender = uCube.eyeAndRadius.xyz + screenRay * bedDist;
    float rawDepth = max(curvedPos.y - floorRender.y, 0.0);
    float depth = (rawBed <= 1e-9) ? 80.0 : rawDepth;

    // Sample local 64x64x2 coastal bathymetry, smooth shore slope, estuarine plume turbidity, river/tidal flow, and rapids.
    float4 shorePlume, flowVort;
    sampleWaterFlowTex(waterFlowTex, worldPosAbs.xz, uWave, shorePlume, flowVort);

    // Compute per-pixel analytic short-crested ocean/lake wave normal (or geometric side normal on cascades).
    float3 normal = normalize(i.geomNormal);
    float whitecap = 0.0;
    float2 waterFlowVel = flowVort.xy;
    if (i.geomNormal.y > 0.5) {
        float4 surf = evalWaveNormal(worldPosAbs.xz, i.baseYDrop.x, range, foot, uWave, depth, shorePlume, flowVort, waterFlowVel);
        normal = surf.xyz;
        whitecap = surf.w;
    }

    // Geometric face orientation determines above-water vs underwater Snell's Window view.
    float eyeDepth = uWave.origin.w;
    bool fromBelow = !isFrontFace && (i.geomNormal.y > 0.5);
    bool hiddenCrestBack = fromBelow && (i.worldPos.y < uCube.eyeAndRadius.y - 0.04);
    bool hiddenUnderTop = (!fromBelow) && (i.geomNormal.y > 0.5) && (eyeDepth > 0.25);
    if (hiddenCrestBack || hiddenUnderTop || ((!fromBelow) && (depth < 0.002) && (i.geomNormal.y > 0.5))) {
        discard;
    }

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float sunCloudVis = (sunDir.y > 0.005)
        ? evalWaterCloudShadow(i.worldPos, sunDir, uShadow.cloudBeyond.x)
        : uShadow.cloudBeyond.x;
    float sunTerrainVis = (sunDir.y > 0.005) ? evalWaterSunShadow(i.worldPos, range) : 1.0;
    float sunVis = sunTerrainVis * sunCloudVis;
    float3 sun = uSky.sunLightAndExp.rgb * sunVis;

    // Pre-sample Snell-refracted seabed color in uniform control flow.
    float shoreLock = smoothstep(0.04, 0.75, depth);
    float refrAmp = clamp(depth * 0.016, 0.0, 0.026) / max(range * 0.10, 0.75) * shoreLock;
    float2 refrUv = clamp(screenUv + float2(normal.x, normal.z) * refrAmp, float2(0.002), float2(0.998));
    // Guard against refracting foreground objects shallower than water or sky pixels behind shallow shoreline seabed.
    float refrBedD = bedDepthTex.SampleLevel(refrUv, 0.0).r;
    bool refrHitsFg = (refrBedD > 1e-9) && (((uWave.camFwdNear.w / refrBedD) / cosFwd) < curvedRange * 0.96);
    bool refrHitsSky = (rawBed > 1e-9) && (refrBedD <= 1e-9);
    float2 useRefrUv = (refrHitsFg || refrHitsSky) ? screenUv : refrUv;
    float3 seabedRaw = bedColorTex.SampleLevel(useRefrUv, 0.0).rgb;

    if (fromBelow) {
        // Underwater upward view: living liquid-glass Snell's Window (48.6° critical cone) & undulating TIR ceiling.
        float3 nDown = -normal;
        float cosUnder = saturate(dot(toEye, nDown));
        float sin2Air = 1.777 * (1.0 - cosUnder * cosUnder);
        float cosAir = sqrt(max(0.001, 1.0 - sin2Air));
        float3 airDir = normalize((-toEye) * 1.333 + nDown * (cosUnder * 1.333 - cosAir));

        float sunDot = max(dot(airDir, sunDir), 0.0);
        float sunDiscClearUp = smoothstep(0.16, 0.72, sunCloudVis);
        float3 windowSun = sun * (pow(sunDot, 36.0) * 0.56 + pow(sunDot, 5.0) * 0.11) * sunDiscClearUp;
        float3 skyThrough = evalSkyRadiance(uSky, normalize(float3(airDir.x, max(airDir.y, 0.05), airDir.z)));
        skyThrough = lerp(skyThrough, uSky.airVeilColor.rgb, saturate(uShadow.cloudBeyond.w) * 0.68);
        float rippleShimmer = clamp(0.72 + (1.0 + nDown.y) * 2.4, 0.55, 1.25);
        float3 windowSky = (skyThrough * float3(0.64, 0.90, 0.98) * 0.72 + windowSun * float3(0.78, 0.96, 1.0)) * rippleShimmer;

        float insideCone = smoothstep(0.56, 0.72, cosUnder);
        float fresnelAir = clamp(pow(1.0 - cosAir, 4.5) * 0.98 + 0.02, 0.02, 1.0);
        float windowTransmit = insideCone * (1.0 - fresnelAir);

        float3 tirRefl = reflect(-toEye, nDown);
        float tirFacet = pow(max(dot(tirRefl, float3(sunDir.x, -sunDir.y, sunDir.z)), 0.0), 14.0) * 0.38;
        float tirRipple = saturate((1.0 + nDown.y) * 4.2);
        float3 tirLiquid = lerp(uWave.scatter.rgb * 4.6, uWave.scatter.rgb * 7.4, tirRipple * 0.55 + tirFacet);
        float3 tirDepthCol = tirLiquid * (uSky.skyAmbientAndSea.rgb * 0.50 + sun * (max(sunDir.y, 0.0) * 0.44));

        float grazingCalm = smoothstep(42.0, 12.0, range);
        float3 underRaw = lerp(tirDepthCol, windowSky, windowTransmit);
        return float4(lerp(tirDepthCol, underRaw, grazingCalm), 1.0);
    }

    // Above-water physical shading (1:1 with sheetSurface.ts).
    float facing = clamp(dot(toEye, normal), 0.02, 1.0);
    float effFacing = lerp(facing, max(facing, microRough * 0.08 + 0.03), microRough * 0.55 * smoothstep(0.02, 0.16, facing));
    float fresnel = min(pow(1.0 - effFacing, 5.0) * 0.98 + 0.02, 0.95);
    float3 rawMirror = reflect(-toEye, normal);
    float3 mirror = normalize(float3(rawMirror.x, max(rawMirror.y, microRough * 0.04 + 0.008), rawMirror.z));

    float3 floorWorld = floorRender + uWave.origin.xyz;
    float caustic = evalWaterCaustics(floorWorld, sunDir, depth, uWave.meta.x, range, foot);
    float3 seabedLit = seabedRaw + seabedRaw * sun * (caustic * 0.38);

    // Estuarine freshwater & suspended-sediment plume mixing (Geyer & MacCready 2014):
    // shifts local Beer-Lambert absorption & scatter from clear sapphire ocean toward mineral-rich river outflow.
    float plumeMix = saturate(shorePlume.w);
    float3 localAbsorb = lerp(uWave.absorption.rgb, float3(0.64, 0.36, 0.32), plumeMix * 0.85);
    float3 localScatter = lerp(uWave.scatter.rgb, float3(0.052, 0.068, 0.050), plumeMix * 0.85);

    float pathLen = depth / max(facing, 0.30);
    float3 transmittance = exp(-localAbsorb * pathLen);
    float directLift = max(dot(normal, sunDir), 0.0);
    float depthShade = lerp(1.0, 0.45, 1.0 - exp(-depth / 18.0));
    float3 deepScatter = localScatter * depthShade
                       * (uSky.skyAmbientAndSea.rgb * 0.48 + sun * (directLift * 0.38 + 0.14));

    // Backlit translucent wave-crest subsurface scattering (SSS).
    float crestLift = smoothstep(0.15, 1.45, worldPosAbs.y - (uWave.meta.w + uWave.meta.y));
    float backLit = pow(max(dot(toEye, -sunDir), 0.0), 4.0) * smoothstep(0.0, 0.14, sunDir.y);
    float steepCrest = saturate((1.0 - normal.y) * 2.8 + crestLift * 0.65);
    float3 sssTint = lerp(float3(0.012, 0.24, 0.22), localScatter * 14.0, 0.55);
    float3 sss = sssTint * sun * (backLit * steepCrest * 0.32);

    float3 underwater = seabedLit * transmittance + deepScatter * (1.0 - transmittance) + sss;

    // Energy-conserving Cox-Munk roughness-normalized Fresnel specular glint (Sun + Moon),
    // strictly gated on whether each light source is actually visible (horizon, twilight contrast,
    // phase/eclipse, terrain shadow occlusion, and unobstructed cloud line-of-sight).
    float specExp = lerp(260.0, 22.0, microRough);
    float specNorm = (specExp + 2.0) / 262.0;
    float glintFresnel = lerp(0.08, 1.0, fresnel);
    float sunDiscClear = smoothstep(0.16, 0.72, sunCloudVis);
    float3 glint = sun * (pow(max(dot(mirror, sunDir), 0.0), specExp) * specNorm * glintFresnel * sunDiscClear * 0.95);

    float3 moonDir = uSky.moonDirAndIllum.xyz;
    float moonAbove = smoothstep(0.0, 0.14, moonDir.y);
    float moonDarkGate = smoothstep(0.01, -0.09, sunDir.y);
    float moonUmbra = uSky.moonSunwardAndUmbra.w;
    float moonPhase = pow(saturate(uSky.moonDirAndIllum.w), 1.35) * (1.0 - moonUmbra * 0.92);
    float moonCloudVis = (sunDir.y <= -0.02 && moonDir.y > 0.015)
        ? evalWaterCloudShadow(i.worldPos, moonDir, uShadow.cloudBeyond.y)
        : uShadow.cloudBeyond.y;
    float moonDiscClear = smoothstep(0.22, 0.76, moonCloudVis);
    float moonTerrainVis = (sunDir.y <= -0.02 && moonDir.y > 0.02) ? evalWaterSunShadow(i.worldPos, range) : 1.0;
    float moonVis = moonAbove * moonDarkGate * moonPhase * moonDiscClear * moonTerrainVis;
    float3 moonGlint = float3(0.0);
    if (moonVis > 0.002) {
        float3 moonAtm = skyTransmittance(uSky, moonDir);
        float3 moonTint = lerp(float3(0.55, 0.68, 0.88), float3(0.65, 0.22, 0.12), moonUmbra * 0.85) * moonAtm;
        float moonSpec = pow(max(dot(mirror, moonDir), 0.0), lerp(180.0, 20.0, microRough)) * specNorm * glintFresnel * 0.22 * moonVis;
        moonGlint = moonTint * moonSpec;
    }

    // Reflected sky canopy: blends clear sky toward overcast cloud deck when cloudy, plus per-pixel cloud-gated aurora reflection.
    float3 reflectedSky = evalSkyRadiance(uSky, mirror);
    float auNight = smoothstep(0.01, -0.10, sunDir.y);
    bool moonCloudMapActive = (sunDir.y <= -0.02) && (moonDir.y > 0.015)
                           && (uSky.moonDirAndIllum.w > 0.04) && (moonUmbra < 0.92);
    float auCloud = (sunDir.y <= -0.02 && !moonCloudMapActive)
        ? evalWaterCloudShadow(i.worldPos, float3(0.0, 1.0, 0.0), uShadow.cloudBeyond.z)
        : (moonCloudMapActive ? min(moonCloudVis, uShadow.cloudBeyond.z) : uShadow.cloudBeyond.z);
    float auCloudClear = smoothstep(0.18, 0.78, auCloud);
    float auVis = uSky.auroraParams.w * auNight * auCloudClear;
    if (auVis > 0.005) {
        reflectedSky += float3(0.06, 0.34, 0.20) * (auVis * smoothstep(0.04, 0.55, mirror.y) * 0.52);
    }
    reflectedSky = lerp(reflectedSky, uSky.airVeilColor.rgb, saturate(uShadow.cloudBeyond.w) * 0.68);
    float3 waterLit = lerp(underwater, reflectedSky, fresnel) + glint + moonGlint;

    // Cellular Voronoi lacy sea-foam (shoreline contact + Iribarren surf + river rapids + maelstrom spirals + waterfalls).
    float2 flowDir = (length(waterFlowVel) > 0.10)
        ? waterFlowVel
        : (float2(-normal.x, -normal.z) * (uWave.meta.z * 0.25 + 0.8));
    float2 foam = evalWaterFoam(worldPosAbs, normal, flowDir, depth, whitecap * 0.92, uWave.meta.x, range, foot);
    float3 flashIrr = evalFlashlight(uSky, i.worldPos, normal) * (1.0 - uSky.sunDiscAndPlain.w);
    float foamCos = dot(normal, sunDir);
    float foamWrap = max(foamCos, 0.0) * 0.88 + smoothstep(-0.25, 0.25, foamCos) * 0.12;
    float3 foamLit = lerp(float3(0.46, 0.58, 0.64), float3(0.84, 0.88, 0.91), foam.y)
                   * (uSky.skyAmbientAndSea.rgb * 0.85 + sun * foamWrap + flashIrr) * INV_PI;
    float3 waterFlash = (uWave.scatter.rgb * 0.95 + float3(0.06, 0.08, 0.09)) * (flashIrr * 0.35);
    float3 aboveColor = lerp(waterLit + waterFlash, foamLit, foam.x);

    float3 relief = lerp(float3(0.20, 0.36, 0.52), float3(0.07, 0.15, 0.30), 1.0 - exp(-depth / 12.0));
    float shoreFeather = smoothstep(0.0, 0.14, depth);
    float3 finalCol = airFade(uSky, lerp(aboveColor, relief, uSky.sunDiscAndPlain.w), viewRay, range);
    float finalAlpha = lerp(shoreFeather, (1.0 - exp(-depth / 0.85)) * shoreFeather, uSky.sunDiscAndPlain.w);
    return float4(finalCol, finalAlpha);
}
