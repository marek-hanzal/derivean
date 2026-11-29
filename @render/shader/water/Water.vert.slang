import Common;
import CubeFace;
import WaterWaves;

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space1);
[[vk::binding(1, 1)]] ConstantBuffer<WaveUniforms> uWave : register(b1, space1);
[[vk::binding(0, 0)]] Sampler2DArray waterFlowTex : register(t0, space0) : register(s0, space0);
[[vk::binding(1, 0)]] StructuredBuffer<uint4> bFaces : register(t1, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube;
[[vk::binding(1, 1)]] ConstantBuffer<WaveUniforms> uWave;
[[vk::binding(0, 0)]] Sampler2DArray waterFlowTex;
[[vk::binding(1, 0)]] StructuredBuffer<uint4> bFaces;
#endif

struct VSOut {
    float4 pos        : SV_Position;
    float3 worldPos   : TEXCOORD0; // render-space displaced vertex position
    float3 geomNormal : TEXCOORD1; // axis-aligned geometric face normal (+Y for sheets, side for voxel water)
    float2 depthDrop  : TEXCOORD2; // x = signed bathymetry at the vertex, y = horizon drop
    nointerpolation uint2 faceZW : TEXCOORD3;
    float2 baseXZ     : TEXCOORD4; // undisplaced render-space XZ for seamless LOD ring clipping
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint faceIdx = vid / 6u;
    uint cornerIdx = vid % 6u;
    uint4 raw = bFaces[faceIdx];
    UnpackedFace f = unpackFace(raw, cornerIdx);

    VSOut o;
    o.worldPos = float3(0.0);
    o.geomNormal = f.normal;
    o.depthDrop = float2(0.0);
    o.faceZW = raw.zw;
    o.baseXZ = float2(0.0);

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

    float3 renderBase = uCube.anchorAndTime.xyz + f.corner * scale;
    float2 worldBaseXZ = renderBase.xz + uWave.origin.xz;
    float vertRange = length(renderBase - uCube.eyeAndRadius.xyz);

    float3 displaced = renderBase;
    float bedDepth = 0.0;
    bool ocean = faceOpenOcean(raw.zw);
    bool isVoxelWave = (uCube.scaleAndClip.z > 0.5 && uCube.scaleAndClip.w < 0.5);
    float fade = ocean ? oceanVertexFade(vertRange) : waveDistanceFade(vertRange);
    if (ocean && !isVoxelWave) displaced.y += uWave.meta.y;
    bool tsunami = ocean && uWave.tsunamiOrigin.z > 0.0 && vertRange < 4200.0;
    if (isVoxelWave) {
        // Active 1/16 voxel-wave mesh already bakes tide + physical 2.5D wave heights into its vertices.
        bedDepth = ocean ? sampleWaterBed(waterFlowTex, worldBaseXZ, uWave).x
                         : sampleWaterCurrent(waterFlowTex, worldBaseXZ, uWave, false).w;
    } else if (uCube.scaleAndClip.z > 0.5 && (tsunami || (fade > 0.0 && (ocean || uWave.stats.w > 0.5)))) {
        bedDepth = ocean ? sampleWaterBed(waterFlowTex, worldBaseXZ, uWave).x
                         : sampleWaterCurrent(waterFlowTex, worldBaseXZ, uWave, false).w;
        float packedDepth = faceWaterBedDepth(raw.zw);
        if (packedDepth >= 0.0) {
            // Clamp by local face bathymetry so waves & tsunamis beyond the 512 m WaterFlowGrid
            // never fall back to 60 m depth and heave through coastal cliffs.
            bedDepth = min(bedDepth, packedDepth);
        }
        // Start range-based short-wave filtering past 180 m so the 100 m outer SWE perimeter matches
        // sampleBoundaryForcing (foot = 0.0) seamlessly while distant LOD boundaries stay 100% watertight.
        float vertFoot = ocean ? (max(0.0, vertRange - 180.0) * 0.004) : 0.0;
        float disp = sampleSurfaceWave(worldBaseXZ, uWave, bedDepth, ocean, vertFoot, fade).height;
        if (!ocean) {
            float4 inl = sampleInlandWater(waterFlowTex, worldBaseXZ, uWave);
            float iceCov = (inl.x > 0.05) ? saturate(inl.w / max(inl.x, 0.01)) : uWave.flowMeta.w;
            disp *= (1.0 - iceCov);
        }
        displaced.y += disp;
    }

    float drop = horizonDrop(displaced, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    o.worldPos = displaced;
    o.depthDrop = float2(bedDepth, drop);
    o.baseXZ = renderBase.xz;
    o.pos = mul(uCube.viewProj, float4(displaced.x, displaced.y - drop, displaced.z, 1.0));
    return o;
}
