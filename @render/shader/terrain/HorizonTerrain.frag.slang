// Authoritative distant 3D terrain & ocean LOD fragment shader: physically based sun/sky lighting, 2-cascade
// cloud shadows, Schlick Fresnel water/ice reflection, blackbody magma, and Rayleigh/Mie aerial perspective haze.
// ZERO procedural height or landform noise: every elevation and material originates from `@simulation`.
import Common;
import Atmosphere;
import Volcano;

struct HorizonUniforms {
    float4x4 viewProj;
    float4 meshOffsetAndRadius; // xyz = mesh.origin - cam.renderOrigin (render space m), w = planetRadius m
    float4 eyeAndTime;          // xyz = cam.eyeRender, w = elapsedSec
    float4 clipBox;             // xy = settled inner clip minXZ (render space), zw = settled inner clip maxXZ
    float4 cloudPlace0;         // xy = near cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudPlace1;         // xy = far cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudBeyond;         // x = fallback sun cloud trans, y = moon trans, z = aurora trans, w = cover
    float4 params;              // x = innerHalfExtentM, y = outerHalfExtentM, z = seaLevelRenderY, w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<HorizonUniforms> uHorizon : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);

[[vk::binding(0, 2)]] Sampler2D cloudShadow0 : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D cloudShadow1 : register(t1, space2) : register(s1, space2);

struct FSIn {
    float3 renderPos   : TEXCOORD0;
    float3 normal      : TEXCOORD1;
    float3 color       : TEXCOORD2;
    float3 surfWeights : TEXCOORD3; // x = water, y = ice, z = molten
    float2 fadeRough   : TEXCOORD4; // x = distanceFade, y = roughness
};

float sampleCloudShadow4(Sampler2D cmap, float2 at) {
    static const float kTap = 0.75 / 512.0;
    return (cmap.SampleLevel(at + float2( kTap,  kTap), 0.0).r
          + cmap.SampleLevel(at + float2(-kTap,  kTap), 0.0).r
          + cmap.SampleLevel(at + float2( kTap, -kTap), 0.0).r
          + cmap.SampleLevel(at + float2(-kTap, -kTap), 0.0).r) * 0.25;
}

float evalCloudShadow(float3 uncurvedPos) {
    float3 sun = uSky.sunDirAndEclipse.xyz;
    if (sun.y <= -0.016 || uHorizon.cloudPlace1.z <= 0.0) return uHorizon.cloudBeyond.x;
    float invY = max(sun.y, 0.12);

    float4 p0 = uHorizon.cloudPlace0;
    float2 foot0 = uncurvedPos.xz - sun.xz * ((uncurvedPos.y - p0.w) / invY);
    float2 at0 = (foot0 - p0.xy) / max(p0.z, 1.0) + 0.5;
    float2 edge0 = min(at0, 1.0 - at0);
    float nearHeld = smoothstep(0.0, 0.06, min(edge0.x, edge0.y)) * ((p0.z > 0.0) ? 1.0 : 0.0);

    float nearLit = (nearHeld > 0.001) ? sampleCloudShadow4(cloudShadow0, at0) : 1.0;
    float farMix = uHorizon.cloudBeyond.x;
    if (nearHeld < 0.999) {
        float4 p1 = uHorizon.cloudPlace1;
        float2 foot1 = uncurvedPos.xz - sun.xz * ((uncurvedPos.y - p1.w) / invY);
        float2 at1 = (foot1 - p1.xy) / max(p1.z, 1.0) + 0.5;
        float2 edge1 = min(at1, 1.0 - at1);
        float farHeld = smoothstep(0.0, 0.06, min(edge1.x, edge1.y)) * ((p1.z > 0.0) ? 1.0 : 0.0);
        if (farHeld > 0.001) {
            farMix = lerp(uHorizon.cloudBeyond.x, sampleCloudShadow4(cloudShadow1, at1), farHeld);
        }
    }
    return lerp(farMix, nearLit, nearHeld);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    // Discard fragments strictly inside the settled voxel / fine-LOD perimeter so local terrain & water own it cleanly.
    if (uHorizon.clipBox.x < uHorizon.clipBox.z && uHorizon.clipBox.y < uHorizon.clipBox.w) {
        if (i.renderPos.x > uHorizon.clipBox.x && i.renderPos.x < uHorizon.clipBox.z &&
            i.renderPos.z > uHorizon.clipBox.y && i.renderPos.z < uHorizon.clipBox.w) {
            discard;
        }
    }

    float3 fromEye = i.renderPos - uHorizon.eyeAndTime.xyz;
    float range = length(fromEye);
    float3 viewDir = fromEye / max(range, 1e-4);
    float3 normal = normalize(i.normal);

    // Reconstruct uncurved datum height for cloud-shadow and volcanic-plume ray projection parity with Cube.frag.
    float drop = horizonDropFrom(i.renderPos.xz, uHorizon.eyeAndTime.xz, uHorizon.meshOffsetAndRadius.w);
    float3 uncurvedPos = float3(i.renderPos.x, i.renderPos.y + drop, i.renderPos.z);

    float ndl = dot(normal, uSky.sunDirAndEclipse.xyz);
    float lit = (ndl > 0.0)
        ? (evalCloudShadow(uncurvedPos) * volcanicSunTrans(uSky.volcano, uncurvedPos, uSky.sunDirAndEclipse.xyz))
        : 0.0;
    float3 light = evalFaceLight(uSky, normal, 1.0, lit) + volcanicIrradiance(uSky.volcano, uncurvedPos, normal);

    float plain = uSky.sunDiscAndPlain.w;
    float3 albedo = lerp(i.color, float3(0.6), plain);
    float3 radiance = albedo * light * INV_PI;

    if (plain < 0.5) {
        float waterW = saturate(i.surfWeights.x);
        float iceW = saturate(i.surfWeights.y);
        float moltenW = saturate(i.surfWeights.z);

        // Distant ocean / lake dielectric Fresnel reflection & solar/lunar glitter (Schlick 1994).
        if (waterW > 0.005) {
            float3 toEye = -viewDir;
            float ndv = saturate(dot(normal, toEye));
            float fresnel = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);
            float3 reflDir = reflect(viewDir, normal);
            float3 skyRefl = evalSkyRadiance(uSky, normalize(float3(reflDir.x, max(reflDir.y, 0.015), reflDir.z)));
            skyRefl = lerp(skyRefl, uSky.airVeilColor.rgb, uSky.groundLightAndVeil.w * 0.55);

            float3 halfSun = normalize(uSky.sunDirAndEclipse.xyz + toEye);
            float specExp = lerp(96.0, 24.0, saturate(i.fadeRough.y * 2.0));
            float sunSpec = pow(max(dot(normal, halfSun), 0.0), specExp) * lit;
            float3 waterRad = lerp(i.color * light * INV_PI, skyRefl, fresnel * 0.90)
                            + uSky.sunLightAndExp.rgb * (sunSpec * (0.20 + 0.80 * fresnel) * 0.55);
            radiance = lerp(radiance, waterRad, waterW);
        }

        // Subtle grazing sky sheen on smooth sea-ice / glacier surfaces.
        if (iceW > 0.005 && waterW < 0.5) {
            float gloss = 1.0 - saturate(i.fadeRough.y);
            if (gloss > 0.20) {
                float ndv = saturate(dot(normal, -viewDir));
                float fresnelI = (0.03 + 0.97 * pow(1.0 - ndv, 5.0)) * gloss * 0.35;
                float3 reflI = reflect(viewDir, normal);
                float3 skyReflI = evalSkyRadiance(uSky, normalize(float3(reflI.x, max(reflI.y, 0.02), reflI.z)));
                radiance += skyReflI * (fresnelI * iceW * (1.0 - waterW));
            }
        }

        // Authoritative exposed magma / Hadean lava incandescence (Gibson, Tsai & Parr 1998; NIST SP 250-43).
        // Matches Cube.frag.slang 500..1802 K crust-to-magma thermal encoding carried in fadeRough.y.
        if (moltenW > 0.005) {
            float voxelK = 500.0 + saturate(i.fadeRough.y) * 1302.0;
            float crustMask = 1.0 - smoothstep(820.0, 1280.0, voxelK);
            float rimHeat = smoothstep(610.0, 960.0, voxelK) * crustMask;
            float3 emberRim = float3(0.18, 0.016, 0.001) * rimHeat;
            float glow = smoothstep(690.0, 1020.0, voxelK);
            float3 incand = lavaBlackbody(voxelK) * (glow * 0.85);
            float3 thermalRad = (radiance + emberRim) * (1.0 - 0.85 * smoothstep(940.0, 1400.0, voxelK)) + incand;
            radiance = lerp(radiance, thermalRad, moltenW);
        }
    }

    // Physical Rayleigh + Mie aerial perspective haze identical to local voxels (`Atmosphere.airFade`).
    float3 outCol = airFade(uSky, radiance, viewDir, range);

    // Smoothly feather the outermost 8% of the horizon mesh into the sky dome radiance so no hard cutoff appears.
    float outerEdge = smoothstep(0.92, 1.0, i.fadeRough.x);
    if (outerEdge > 0.001) {
        float3 skyCol = (plain > 0.5)
            ? float3(0.58, 0.62, 0.68)
            : lerp(evalSkyRadiance(uSky, normalize(float3(viewDir.x, max(viewDir.y, 0.0), viewDir.z))),
                   uSky.airVeilColor.rgb, uSky.groundLightAndVeil.w * 0.65);
        outCol = lerp(outCol, skyCol, outerEdge);
    }

    return float4(outCol, 1.0);
}
