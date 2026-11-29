// Cohesive surface optics for ocean, inland, freshwater-ice and 1/16 voxel-wave water (443 lines).
import Common;
import Atmosphere;
import CubeFace;
import LavaLighting;
import Volcano;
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
[[vk::binding(7, 2)]] Sampler2D cloudShadow1       : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray waterFlowTex  : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D voxelWaveOpticsTex : register(t9, space2) : register(s9, space2);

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
    if (lightDir.y <= -0.016 || uShadow.cloudPlace1.z <= 0.0) return fallbackTrans;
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

// View-space Z from the reversed depth buffer and the corresponding world ray.
float3 bedAtUv(float2 uv, float viewZ) {
    float2 ndc = 2.0 * uv - 1.0;
    float3 viewOffset = float3(ndc.x * uWave.screenInv.z, -ndc.y * uWave.screenInv.w, -1.0) * viewZ;
    return uCube.eyeAndRadius.xyz + mul(transpose(uCube.view), float4(viewOffset, 0.0)).xyz;
}

float opticalFloorDepth(float3 curvedFloor, float surfaceY) {
    float floorY = curvedFloor.y + horizonDrop(curvedFloor, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    return surfaceY - floorY;
}

float dielectricFresnel(float incident, float transmitted, float eta) {
    float rs = (incident - eta * transmitted) / max(incident + eta * transmitted, 1e-4);
    float rp = (eta * incident - transmitted) / max(eta * incident + transmitted, 1e-4);
    return saturate(0.5 * (rs * rs + rp * rp));
}

float windowTransmission(float incident, float ior) {
    float airCos2 = 1.0 - ior * ior * (1.0 - incident * incident);
    return airCos2 > 0.0 ? 1.0 - dielectricFresnel(incident, sqrt(airCos2), 1.0 / ior) : 0.0;
}

struct FSIn {
    float4 svPos      : SV_Position;
    float3 worldPos   : TEXCOORD0;
    float3 geomNormal : TEXCOORD1;
    float2 depthDrop  : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
    float2 baseXZ     : TEXCOORD4;
};

[shader("fragment")]
float4 fsMain(FSIn i, bool isFrontFace : SV_IsFrontFace) : SV_Target0 {
    uint lvl = min(faceLevel(i.faceZW), MAX_CUBE_LEVELS - 1u);
    LevelRow row = uCube.levels[lvl];
    float edge = row.ownMinAndEdge.w;
    float yEdge = row.innerMaxAndYEdge.w;
    // Clip LOD rings against the undisplaced face footprint.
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
    float3 curvedPos = float3(i.worldPos.x, i.worldPos.y - i.depthDrop.y, i.worldPos.z);
    float3 fromEyeCurved = curvedPos - uCube.eyeAndRadius.xyz;
    float curvedRange = max(length(fromEyeCurved), 1e-4);
    float3 screenRay = fromEyeCurved / curvedRange;

    // Evaluate the pixel footprint in uniform control flow.
    float foot = clamp(max(length(ddx(worldPosAbs.xz)), length(ddy(worldPosAbs.xz))), 0.005, 500.0);
    float glintRoughness = waterGlintRoughness(foot, uWave.meta.z);

    // Screen depth determines geometric contact and locates the sampled bed.
    // Prefer a stable world-space optical column wherever wet terrain was sampled.
    float2 screenUv = i.svPos.xy * uWave.screenInv.xy;
    float rawBed = bedDepthTex.SampleLevel(screenUv, 0.0).r;
    float nearZ = uWave.camFwdNear.w;
    float waterViewZ = dot(fromEyeCurved, uWave.camFwdNear.xyz);
    float floorViewZ = rawBed > 1e-9 ? nearZ / rawBed : 2000.0;
    float3 floorRender = bedAtUv(screenUv, floorViewZ);
    float screenDepth = rawBed > 1e-9 ? max(opticalFloorDepth(floorRender, i.worldPos.y), 0.0) : 80.0;

    bool ocean = faceOpenOcean(i.faceZW);
    bool sheet = lvl != 0u;
    float voxelFoam = sheet ? 0.0 : faceWaterFoam(i.faceZW);
    float voxelTurbidity = 0.0;
    if (!sheet && uCube.scaleAndClip.z > 0.5 && uWave.voxelWaveBox.w > 0.5) {
        float2 wuv = (worldPosAbs.xz - uWave.voxelWaveBox.xy) * uWave.voxelWaveBox.z;
        if (all(wuv >= 0.0) && all(wuv <= 1.0)) {
            float4 wopt = voxelWaveOpticsTex.SampleLevel(wuv, 0.0);
            voxelFoam = max(voxelFoam, wopt.r);
            voxelTurbidity = wopt.g;
        }
    }
    float4 localBed = sampleWaterBed(waterFlowTex, worldPosAbs.xz, uWave);
    float4 current = sampleWaterCurrent(waterFlowTex, worldPosAbs.xz, uWave, ocean);
    float4 inland = !ocean ? sampleInlandWater(waterFlowTex, worldPosAbs.xz, uWave) : float4(0.0);
    float2 waterFlowVel = current.xy;
    float coverage = ocean ? current.z : inland.x;
    float column = current.w / max(coverage, 0.01);
    if (ocean) column += worldPosAbs.y - (uWave.meta.w + uWave.meta.y);
    float depthTrust = sheet ? smoothstep(0.30, 0.86, coverage) : 0.0;
    float depth = lerp(screenDepth, max(column, 0.0), depthTrust);
    float fetchMeters = inland.y / max(inland.x, 0.01);

    // Spatially resolved freshwater lake/river ice lid (Stefan 1891; Ashton 1986):
    // inside the 512 m WaterFlowGrid use per-cell flow-aware iceCover; outside use lapse-adjusted live air temp.
    bool saline = faceSalineWater(i.faceZW);
    float freshIce = 0.0;
    if (!ocean) {
        float freezePoint = saline ? -1.91 : 0.0;
        float farTempC = uWave.freshAbsorption.w - 0.0065 * (worldPosAbs.y - uWave.absorption.w);
        float farIce = smoothstep(freezePoint - 0.15, freezePoint - 3.6, farTempC);
        if (sheet || uCube.scaleAndClip.z > 0.5) {
            // Use spatially resolved WaterFlowGrid ice cover on both level-1+ sheets and level-0 voxel-wave rivers.
            float gridIce = saturate(inland.w / max(inland.x, 0.01));
            float trust = smoothstep(0.30, 0.86, coverage);
            freshIce = lerp(farIce, gridIce, trust);
        } else {
            // Calm shallow sub-voxel puddles skim-freeze directly with local air temperature.
            freshIce = smoothstep(freezePoint - 0.2, freezePoint - 4.0, farTempC);
        }
    }

    float plume = max(saturate(localBed.w) * 0.82, voxelTurbidity * 0.85);
    float3 baseAbsorb = saline ? uWave.absorption.rgb : uWave.freshAbsorption.rgb;
    float3 baseScatter = saline ? uWave.scatter.rgb : uWave.freshScatter.rgb;
    float3 localAbsorb = lerp(baseAbsorb, float3(0.64, 0.36, 0.32), plume);
    float3 localScatter = lerp(baseScatter, float3(0.052, 0.068, 0.050), plume);

    float3 normal = normalize(i.geomNormal);
    float aeration = 0.0;
    float waveCrest01 = 0.0;
    if (i.geomNormal.y > 0.5) {
        // Geometry fades with tessellation reach. Resolved lighting keeps its
        // long ocean swell bands far across the horizon until their projected wavelength runs out.
        float fade = ocean ? (1.0 - smoothstep(3200.0, 14000.0, range)) : waveDistanceFade(range);
        float waveDepth = ocean ? localBed.x : i.depthDrop.x;
        SurfaceWave wave = {};
        if (sheet && (ocean || uWave.stats.w > 0.5)) {
            wave = sampleSurfaceWave(worldPosAbs.xz, uWave, waveDepth, ocean, foot, fade);
        }
        float2 windDir = uWave.comps[2].dirAmpK.xy;
        if (length(windDir) < 0.1) windDir = float2(0.8, 0.6);
        float openFrac = 1.0 - freshIce;
        float2 ripple = waterDetailSlope(worldPosAbs.xz, waterFlowVel, uWave.meta.x, uWave.meta.z, windDir, foot, depth, fetchMeters, ocean, uWave.stats.x) * openFrac;
        float2 rain = rainRippleSlope(worldPosAbs.xz, uWave.meta.x, uWave.stats.z, range, foot) * openFrac;
        float2 slope = wave.slope * openFrac + ripple + rain;
        normal = normalize(float3(-slope.x, 1.0, -slope.y));
        float oceanSwellFoam = 0.0;
        if (ocean) {
            // Sub-grid crest shading & delicate whitecap streaks on steep swell faces visible from altitude.
            float slopeMag = length(slope);
            float crestH = sheet ? wave.height : (worldPosAbs.y - (uWave.meta.w + uWave.meta.y));
            waveCrest01 = saturate(crestH / max(0.45 * uWave.stats.x, 0.35) * 0.5 + 0.5);
            oceanSwellFoam = smoothstep(0.24, 0.52, slopeMag) * saturate(uWave.stats.x / 1.8) * (1.0 - smoothstep(4500.0, 14000.0, range)) * 0.42;
        }
        aeration = ocean ? max(max(wave.foam, oceanSwellFoam), voxelFoam) : max(max(current.z * 0.70, inland.z * 0.82), voxelFoam) * openFrac;
    } else if (!sheet) {
        // Tilt vertical 1/16 voxel-wave riser normals slightly upward so 7.8 mm steps read crisply
        // without flashing 1px white grazing-angle Fresnel aliasing sparks.
        if (abs(i.geomNormal.y) < 0.5) {
            normal = normalize(lerp(i.geomNormal, float3(0.0, 1.0, 0.0), 0.38));
        }
        if (voxelFoam > 0.01) aeration = max(aeration, voxelFoam);
    }

    // Integrate a small angular footprint across the critical-angle boundary.
    // Compute the derivative before divergent front/back-face tests.
    float underFacing = saturate(dot(toEye, -normal));
    float criticalWidth = clamp(fwidth(underFacing) * 0.75 + 0.013 + 0.028 * glintRoughness, 0.013, 0.12);

    // The rasterized surface orientation and scene depth select the first interface.
    bool fromBelow = !isFrontFace && i.geomNormal.y > 0.5;
    if (!fromBelow && i.geomNormal.y > 0.5 && screenDepth < 0.002) discard;

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float sunCloudVis = (sunDir.y > -0.016)
        ? evalWaterCloudShadow(i.worldPos, sunDir, uShadow.cloudBeyond.x)
        : uShadow.cloudBeyond.x;
    float sunTerrainVis = (sunDir.y > -0.016) ? evalWaterSunShadow(i.worldPos, range) : 1.0;
    float sunVis = sunTerrainVis * sunCloudVis * volcanicSunTrans(uSky.volcano, i.worldPos, sunDir);
    float3 sun = uSky.sunLightAndExp.rgb * sunVis;

    if (fromBelow) {
        // Snell's window uses the same wave slopes as the topside surface.
        const float ior = 1.333;
        float3 nDown = -normal;
        float cosUnder = underFacing;
        float airCos2 = 1.0 - ior * ior * (1.0 - cosUnder * cosUnder);
        float cosAir = sqrt(max(airCos2, 0.0));
        float3 airDir = normalize(viewRay * ior + nDown * (cosUnder * ior - cosAir));
        float windowTransmit = 0.5 * windowTransmission(cosUnder, ior)
            + 0.25 * windowTransmission(max(0.0, cosUnder - criticalWidth), ior)
            + 0.25 * windowTransmission(min(1.0, cosUnder + criticalWidth), ior);

        float sunDot = saturate(dot(airDir, sunDir));
        float3 windowSun = sun * (pow(sunDot, 180.0) * 0.36 + pow(sunDot, 10.0) * 0.055)
                              * smoothstep(0.16, 0.72, sunCloudVis);
        float3 skyThrough = evalSkyRadiance(uSky, normalize(float3(airDir.x, max(airDir.y, 0.003), airDir.z)));
        float skyGradient = lerp(0.78, 1.12, sqrt(saturate(airDir.y)));
        skyThrough = lerp(skyThrough, uSky.airVeilColor.rgb * skyGradient, saturate(uShadow.cloudBeyond.w) * 0.56);
        float3 windowSky = skyThrough * 0.84 + windowSun;

        // A reflected underwater ray looks into the volume. Darker at depth, with
        // a bounded downwelling highlight on wave facets near the lit surface.
        float3 tirRay = reflect(viewRay, nDown);
        float down = saturate(-tirRay.y);
        float3 tirLight = uSky.skyAmbientAndSea.rgb * lerp(0.66, 0.30, down)
                        + sun * max(sunDir.y, 0.0) * (0.18 + 0.22 * pow(saturate(dot(tirRay, sunDir * float3(1.0, -1.0, 1.0))), 7.0));
        float3 tirLiquid = localScatter * 5.0 * tirLight;
        float3 underOut = lerp(tirLiquid, windowSky, windowTransmit);
        if (freshIce > 0.01) {
            float3 iceCeiling = float3(0.56, 0.72, 0.82) * (uSky.skyAmbientAndSea.rgb * 0.45 + sun * 0.22);
            underOut = lerp(underOut, iceCeiling, freshIce * 0.76);
        }
        return float4(underOut, 1.0);
    }

    // Refraction offsets a shallow bed sample in screen space. Its hit is
    // reconstructed using its own ray; feather disagreement at geometry silhouettes.
    float3 seabedRaw = bedColorTex.SampleLevel(screenUv, 0.0).rgb;
    if (rawBed > 1e-9 && i.geomNormal.y > 0.5 && screenDepth < 8.0) {
        const float invIor = 1.0 / 1.333;
        float3 flatRefr = refract(screenRay, i.geomNormal, invIor);
        float3 tiltedRefr = refract(screenRay, normal, invIor);
        float rayDepth = min(depth, 3.0) * smoothstep(0.06, 0.50, screenDepth);
        float3 shift = rayDepth * (tiltedRefr / max(-tiltedRefr.y, 0.55) - flatRefr / max(-flatRefr.y, 0.55));
        float4 shiftedClip = mul(uCube.viewProj, float4(floorRender + shift, 1.0));
        float4 bedClip = mul(uCube.viewProj, float4(floorRender, 1.0));
        float2 uvShift = float2(0.5, -0.5) * (shiftedClip.xy / max(shiftedClip.w, 1e-4)
                                              - bedClip.xy / max(bedClip.w, 1e-4));
        float2 refrUv = screenUv + clamp(uvShift, -0.008, 0.008);
        float edge = min(min(refrUv.x, refrUv.y), 1.0 - max(refrUv.x, refrUv.y));
        float rawRefr = bedDepthTex.SampleLevel(saturate(refrUv), 0.0).r;
        if (rawRefr > 1e-9 && edge > 0.0) {
            float refrZ = nearZ / rawRefr;
            float refrDepth = opticalFloorDepth(bedAtUv(refrUv, refrZ), i.worldPos.y);
            float agreement = 1.0 - smoothstep(0.045 + 0.025 * screenDepth,
                                              0.26 + 0.09 * screenDepth, abs(refrDepth - screenDepth));
            float behind = smoothstep(0.015, 0.22, min(refrZ, floorViewZ) - waterViewZ);
            float visible = agreement * behind * smoothstep(0.0, 0.015, edge)
                          * smoothstep(0.015, 0.16, refrDepth) * (1.0 - smoothstep(5.0, 8.0, screenDepth));
            seabedRaw = lerp(seabedRaw, bedColorTex.SampleLevel(refrUv, 0.0).rgb, visible);
        }
    }

    // Unpolarized dielectric Fresnel and transmitted path via Snell
    // (Pharr, Jakob & Humphreys 2023, docs/credits/rendering.md).
    const float ior = 1.333;
    float facing = clamp(dot(toEye, normal), 0.001, 1.0);
    float cosWater = sqrt(1.0 - (1.0 - facing * facing) / (ior * ior));
    float fresnel = dielectricFresnel(facing, cosWater, ior);
    float3 rawMirror = reflect(-toEye, normal);
    float3 mirror = normalize(float3(rawMirror.x, max(rawMirror.y, 0.006), rawMirror.z));

    float3 floorWorld = floorRender + uWave.origin.xyz;
    float caustic = (rawBed > 1e-9) ? evalWaterCaustics(floorWorld, sunDir, depth, uWave.meta.x, range, foot) : 0.0;
    // Redistribute a small share of the baked bed light in screen space.
    float causticVis = smoothstep(0.0, 0.35, sunDir.y) * sunVis;
    float3 seabedLit = seabedRaw * (1.0 + caustic * causticVis * 0.15);

    // Beer-Lambert on the two legs of the bed return. The incident path is
    // approximated by an effective diffuse downwelling cosine.
    float3 transmittance = exp(-localAbsorb * (depth / cosWater));
    float3 bedLightPath = exp(-localAbsorb * (depth / 0.80));
    float bedVisible = rawBed > 1e-9 ? smoothstep(0.0, 0.012, floorViewZ - waterViewZ) : 0.0;
    // A grazing ray can hit a far bank through the surface. A trusted local
    // column lets us fade that incompatible bed return before the sky boundary.
    float depthMismatch = abs(screenDepth - max(column, 0.0));
    float bedMatches = 1.0 - smoothstep(0.45 + depth * 0.14, 2.1 + depth * 0.45, depthMismatch);
    float grazing = 1.0 - smoothstep(0.16, 0.60, facing);
    bedVisible *= lerp(1.0, bedMatches, depthTrust * grazing);

    float directLift = max(dot(normal, sunDir), 0.0);
    // Wave-crest subsurface forward-scatter (viewRay aligned with sunDir = backlit crest) & trough cavity darkening (Mobley 1994).
    float troughShade = ocean ? lerp(0.72, 1.24, waveCrest01) : 1.0;
    float sssCrest = ocean ? (pow(saturate(dot(viewRay, sunDir) * 0.5 + 0.5), 2.5) * waveCrest01 * max(sunDir.y, 0.0) * 0.55) : 0.0;
    float3 deepScatter = localScatter * troughShade
                       * (uSky.skyAmbientAndSea.rgb * (0.58 + 0.42 * directLift)
                          + sun * (directLift * 0.52 + sssCrest));
    float3 underwater = seabedLit * transmittance * bedLightPath * bedVisible + deepScatter * (1.0 - transmittance);

    // A bounded angular disk lobe replaces a fraction of the sky inside the Fresnel reflection.
    float specExp = lerp(380.0, 52.0, glintRoughness);
    float horizonVis = smoothstep(0.0, 0.03, sunDir.y);
    float sunDiscClear = smoothstep(0.16, 0.72, sunCloudVis);
    float sunGlint = pow(saturate(dot(rawMirror, sunDir)), specExp) * horizonVis * sunDiscClear * sunTerrainVis;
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
    float moonGlint = 0.0;
    float3 moonRadiance = float3(0.0);
    if (moonVis > 0.002) {
        float3 moonAtm = skyTransmittance(uSky, moonDir);
        moonRadiance = lerp(float3(0.55, 0.68, 0.88), float3(0.65, 0.22, 0.12), moonUmbra * 0.85) * moonAtm;
        moonGlint = pow(saturate(dot(rawMirror, moonDir)), specExp) * moonVis * 0.30;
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
    // Approximate the unresolved angular sky integral (Bruneton et al. 2010).
    // Retain horizon-to-zenith contrast even under overcast and soften the
    // grazing transition into reflection directions bound for the water itself.
    float skyUp = sqrt(saturate(mirror.y));
    float3 cloudSky = uSky.airVeilColor.rgb * lerp(0.72, 1.16, skyUp);
    reflectedSky = lerp(reflectedSky, cloudSky, saturate(uShadow.cloudBeyond.w) * 0.68);
    float roughHorizon = lerp(0.026, 0.09, glintRoughness);
    float horizonSky = smoothstep(-roughHorizon, roughHorizon, rawMirror.y);
    reflectedSky = lerp(reflectedSky * 0.56, reflectedSky, horizonSky);
    reflectedSky = lerp(reflectedSky, uSky.sunLightAndExp.rgb * 0.42, sunGlint);
    reflectedSky = lerp(reflectedSky, moonRadiance, moonGlint);
    float3 waterLit = lerp(underwater, reflectedSky, fresnel);

    float foam = waterFoam(worldPosAbs, i.geomNormal, waterFlowVel, aeration, uWave.meta.x, foot);
    float3 flashIrr = evalFlashlight(uSky, i.worldPos, normal) * (1.0 - uSky.sunDiscAndPlain.w)
                    + volcanicIrradiance(uSky.volcano, i.worldPos, normal) + lavaIrradiance(uSky, i.worldPos, normal);
    float foamCos = max(dot(normal, sunDir), 0.0);
    float3 foamLit = float3(0.68, 0.73, 0.74)
                   * (uSky.skyAmbientAndSea.rgb + sun * foamCos + flashIrr) * INV_PI;
    float3 waterFlash = (localScatter * 0.95 + float3(0.06, 0.08, 0.09)) * (flashIrr * 0.35);
    float3 aboveColor = lerp(waterLit + waterFlash, foamLit, foam);

    // Physical freshwater lake & river ice crust (translucent dark-blue black ice + hairline thermal
    // pressure cracks + windblown snow-frost patches + crisp dielectric grazing reflection).
    if (freshIce > 0.01 && i.geomNormal.y > 0.5) {
        float iceMask = smoothstep(0.04, 0.85, freshIce);
        float nBroad = waveNoise(worldPosAbs.xz * 0.065);
        float nMed = waveNoise(worldPosAbs.xz * 0.32 + float2(11.3, 4.7));
        float crackA = abs(waveNoise(worldPosAbs.xz * 0.55 + float2(nBroad * 1.4, -nBroad * 1.1)) - 0.5);
        float crackB = abs(waveNoise(worldPosAbs.xz * 1.45 + float2(-nMed * 0.9, nBroad * 1.6) + float2(23.1, 17.4)) - 0.5);
        float crackDetail = 1.0 - smoothstep(0.6, 5.5, foot);
        float cracks = max(1.0 - smoothstep(0.008, 0.032, crackA),
                           (1.0 - smoothstep(0.007, 0.026, crackB)) * 0.65) * crackDetail;
        float frostNoise = smoothstep(0.34, 0.78, nBroad * 0.65 + nMed * 0.35);
        float snowFrost = saturate(uWave.freshScatter.w * 0.85 * frostNoise + freshIce * 0.14 * frostNoise);

        // Shallow frozen shorelines remain semi-translucent dark black ice revealing submerged rocks beneath.
        float3 blackIceAlbedo = lerp(float3(0.14, 0.24, 0.32), float3(0.32, 0.45, 0.54), nBroad * 0.55 + nMed * 0.25);
        float3 iceAlbedo = lerp(blackIceAlbedo, float3(0.76, 0.83, 0.88), saturate(snowFrost + cracks * 0.68));
        float iceCos = max(dot(i.geomNormal, sunDir), 0.0);
        float3 iceDiffuse = iceAlbedo * (uSky.skyAmbientAndSea.rgb + sun * iceCos + flashIrr) * INV_PI;
        float iceFresnel = dielectricFresnel(facing, sqrt(max(0.0, 1.0 - (1.0 - facing * facing) / (1.309 * 1.309))), 1.309);
        float3 iceSpecular = lerp(reflectedSky, uSky.sunLightAndExp.rgb * 0.38, sunGlint * 0.65) * (1.0 - snowFrost * 0.72);
        float3 crystalCore = lerp(underwater * 0.58 + iceDiffuse * 0.48, iceDiffuse, saturate(0.45 + snowFrost * 0.55 + cracks * 0.35));
        float3 iceLit = lerp(crystalCore, iceSpecular, saturate(iceFresnel * (0.82 - 0.55 * snowFrost)));
        aboveColor = lerp(aboveColor, iceLit, iceMask);
    }

    float3 relief = lerp(float3(0.20, 0.36, 0.52), float3(0.07, 0.15, 0.30), 1.0 - exp(-depth / 12.0));
    float shoreFeather = smoothstep(0.0, 0.14, screenDepth);
    float3 finalCol = airFade(uSky, lerp(aboveColor, relief, uSky.sunDiscAndPlain.w), viewRay, range);
    float finalAlpha = lerp(shoreFeather, (1.0 - exp(-depth / 0.85)) * shoreFeather, uSky.sunDiscAndPlain.w);
    return float4(finalCol, finalAlpha);
}
