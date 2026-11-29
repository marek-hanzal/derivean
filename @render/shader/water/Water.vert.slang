import Common;
import CubeFace;

struct WaveCompGpu {
    float4 dirAmpLen;  // x = dirX, y = dirZ, z = amplitude m, w = wavelength m
    float4 spdSteepPh; // x = speed m/s, y = steepness Q, z = phase rad, w = unused
};

struct WaveUniforms {
    float4 meta;       // x = time s, y = tideHeight m, z = windSpeed m/s, w = significantHeight m
    float4 absorption; // rgb = Beer-Lambert k(R,G,B), w = rainIntensity
    float4 scatter;    // rgb = backscatter albedo, w = unused
    WaveCompGpu comps[6];
};

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space1);
[[vk::binding(1, 1)]] ConstantBuffer<WaveUniforms> uWave : register(b1, space1);
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube;
[[vk::binding(1, 1)]] ConstantBuffer<WaveUniforms> uWave;
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces;
#endif

struct VSOut {
    float4 pos      : SV_Position;
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    float  foam     : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint faceIdx = vid / 6u;
    uint cornerIdx = vid % 6u;
    uint4 raw = bFaces[faceIdx];
    UnpackedFace f = unpackFace(raw, cornerIdx);

    VSOut o;
    o.worldPos = float3(0.0);
    o.normal = f.normal;
    o.foam = 0.0;
    o.faceZW = raw.zw;

    if (!f.held) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        return o;
    }

    float3 scale = float3(uCube.scaleAndClip.x, uCube.scaleAndClip.y, uCube.scaleAndClip.x);
    if (uCube.scaleAndClip.z > 0.5) {
        uint lvl = min(f.level, MAX_CUBE_LEVELS - 1u);
        LevelRow row = uCube.levels[lvl];
        float3 midWorld = uCube.anchorAndTime.xyz + f.middle * scale;
        float3 pad = scale * (f.halfSpan + 0.55);
        float3 past = max(row.ownMinAndEdge.xyz - midWorld, midWorld - row.ownMaxAndPad.xyz) - pad;
        bool outsideOwn = max(max(past.x, past.y), past.z) > row.ownMaxAndPad.w;
        float3 within = min(midWorld - row.innerMinAndZero.xyz, row.innerMaxAndYEdge.xyz - midWorld) - pad;
        bool insideFiner = min(min(within.x, within.y), within.z) > 0.0;
        if (outsideOwn || insideFiner) {
            o.pos = float4(2.0, 2.0, 0.0, 1.0);
            return o;
        }
    }

    float3 world = uCube.anchorAndTime.xyz + f.corner * scale;

    // Apply authoritative 6-component Gerstner wave spectrum on upward-facing water surfaces near the camera.
    float dist = length(world.xz - uCube.eyeAndRadius.xz);
    float waveMask = (f.normal.y > 0.5) ? (1.0 - smoothstep(140.0, 720.0, dist)) : 0.0;

    float3 disp = float3(0.0);
    float3 nAccum = float3(0.0, 1.0, 0.0);
    float crest = 0.0;
    if (waveMask > 0.005) {
        float2 pWorld = world.xz + uCube.grainAnchor.xz;
        float t = uWave.meta.x;
        for (int k = 0; k < 6; ++k) {
            float amp = uWave.comps[k].dirAmpLen.z * waveMask;
            if (amp <= 0.001) continue;
            float2 d = uWave.comps[k].dirAmpLen.xy;
            float wl = max(uWave.comps[k].dirAmpLen.w, 1.0);
            float wn = TWO_PI / wl;
            float ph = wn * dot(d, pWorld) - uWave.comps[k].spdSteepPh.x * wn * t + uWave.comps[k].spdSteepPh.z;
            float s = sin(ph);
            float c = cos(ph);
            float q = clamp(uWave.comps[k].spdSteepPh.y, 0.0, 0.75) / max(wn * amp * 6.0, 1.0);
            disp.x += q * amp * d.x * c;
            disp.z += q * amp * d.y * c;
            disp.y += amp * s;
            nAccum.x -= d.x * wn * amp * c;
            nAccum.z -= d.y * wn * amp * c;
            crest += max(0.0, s) * (amp / max(wl * 0.08, 0.25));
        }
        world += disp;
        world.y += uWave.meta.y * waveMask;
        o.normal = normalize(nAccum);
        o.foam = saturate((crest - 0.55) * 1.4) * waveMask;
    }

    float drop = horizonDrop(world, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    o.worldPos = world;
    o.pos = mul(uCube.viewProj, float4(world.x, world.y - drop, world.z, 1.0));
    return o;
}
