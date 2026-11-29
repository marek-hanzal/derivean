module CubeFace;

// 15 cube levels: level 0 = 0.125 m voxels, levels 1..14 = 0.25 m .. 2048 m far cubes.
public static const uint MAX_CUBE_LEVELS = 16u;

public struct LevelRow {
    public float4 ownMinAndEdge;   // xyz = own box min (render space), w = horizontal edge m
    public float4 ownMaxAndPad;    // xyz = own box max (render space), w = max outward margin m
    public float4 innerMinAndZero; // xyz = finer-level box min (render space), w = unused
    public float4 innerMaxAndYEdge;// xyz = finer-level box max (render space), w = vertical edge m
};

public struct CubeUniforms {
    public float4x4 viewProj;
    public float4x4 view;
    public float4 eyeAndRadius;    // xyz = camera pos (render space), w = sphereRadius m
    public float4 anchorAndTime;   // xyz = batch origin in render space, w = elapsed time s
    public float4 grainAnchor;     // xyz = render origin modulo ground repeat (world grain stability), w = magmaId
    public float4 scaleAndClip;    // x = edge m, y = yEdge m, z = clipEnabled [0/1], w = ash material id for terrain
    public LevelRow levels[MAX_CUBE_LEVELS];
};

public struct UnpackedFace {
    public float3 corner;   // corner in local cubes from batch anchor
    public float3 middle;   // face center in local cubes from batch anchor
    public float3 normal;   // axis-aligned face normal
    public float2 across;   // 0..1 across quad (lowU/lowV at 0)
    public uint level;
    public float halfSpan;
    public bool held;
    public bool isTop;
};

int signExtend16(uint v) {
    return (v >= 32768u) ? (int(v) - 65536) : int(v);
}

// Unpacks one quad vertex (cornerIdx in 0..5 for two CCW triangles) from the 4-word packed face format.
public UnpackedFace unpackFace(uint4 f, uint cornerIdx) {
    // Two triangles covering [0,1]x[0,1]: (0,0)-(1,0)-(1,1) and (0,0)-(1,1)-(0,1)
    static const float2 quadPos[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0),
        float2(0.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    float plane = float(signExtend16(f.x & 0xFFFFu));
    float lowU  = float(signExtend16((f.x >> 16u) & 0xFFFFu));
    float lowV  = float(signExtend16(f.y & 0xFFFFu));
    float sizeU = float((f.y >> 16u) & 0xFFFFu);
    float sizeV = float(f.z & 0xFFFFu);

    uint axis     = f.w & 3u;
    bool negative = ((f.w >> 2u) & 1u) == 1u;
    uint level    = (f.w >> 3u) & 15u;
    float rise    = float((f.w >> 7u) & 255u) / 256.0;
    float cap     = float((f.w >> 15u) & 1u);

    float facing = negative ? -1.0 : 1.0;
    float p = plane - facing * cap / 64.0;

    float2 gp = quadPos[cornerIdx];
    float2 across = float2(negative ? (1.0 - gp.x) : gp.x, gp.y);
    float u = lowU + across.x * sizeU;
    float v = lowV + across.y * sizeV;
    float midU = lowU + sizeU * 0.5;
    float midV = lowV + sizeV * 0.5;

    float3 corner;
    float3 middle;
    float3 normal;
    if (axis == 0u) {
        corner = float3(p, u, v);
        middle = float3(p, midU, midV);
        normal = float3(facing, 0.0, 0.0);
    } else if (axis == 1u) {
        corner = float3(v, p, u);
        middle = float3(midV, p, midU);
        normal = float3(0.0, facing, 0.0);
    } else {
        corner = float3(u, v, p);
        middle = float3(midU, midV, p);
        normal = float3(0.0, 0.0, facing);
    }
    // Thin terrain cover uses the high byte of the source face's occlusion word (PackFaces.cpp).
    uint cover = (f.w >> 18u) & 255u;
    if (cover != 0u) {
        uint rawTop = cover & 15u;
        float top = float((axis != 1u && rawTop == 0u) ? 16u : rawTop) / 16.0;
        if (axis == 1u) {
            corner.y += top;
            middle.y += top;
        } else {
            float bottom = float(cover >> 4u) / 16.0;
            float alongY = axis == 0u ? across.x : across.y;
            corner.y += lerp(bottom, top, alongY) - alongY;
            middle.y += (bottom + top) * 0.5 - 0.5;
        }
    }
    corner.y += rise;
    middle.y += rise;

    UnpackedFace outF;
    outF.corner = corner;
    outF.middle = middle;
    outF.normal = normal;
    outF.across = across;
    outF.level = level;
    outF.halfSpan = max(sizeU, sizeV) * 0.5;
    outF.held = sizeU > 0.0;
    outF.isTop = (axis == 1u) && !negative;
    return outF;
}

// The high bit of the packed material byte is the molten phase (material/constant/Materials.hpp).
public uint faceMaterial(uint2 zw) { return (zw.x >> 16u) & 127u; }
public bool faceMolten(uint2 zw) { return (zw.x & (1u << 23u)) != 0u; }
public uint faceOcclusion(uint2 zw) { return (zw.x >> 24u) & 255u; }
public uint faceLevel(uint2 zw) { return (zw.y >> 3u) & 15u; }

// Bit 16: connected marine sheet on water, OR cold moisture+mixture surfaceState flag on terrain (PackFaces.cpp).
public bool faceOpenOcean(uint2 faceZW) { return (faceZW.y & (1u << 16u)) != 0u; }
public bool faceHasSurfaceState(uint2 faceZW) { return (faceZW.y & (1u << 16u)) != 0u; }

// Detached marine pools use seawater optics without open-ocean dynamics.
public bool faceSalineWater(uint2 faceZW) { return (faceZW.y & (1u << 17u)) != 0u; }

// Raw 6-bit auxiliary field in bits 26..31.
public uint faceAux6(uint2 faceZW) { return (faceZW.y >> 26u) & 63u; }

// On terrain: bits 26..31 carry quantized temperature [500..1802 K] when bit 16 == 0,
// OR 3-bit pore moisture [0..7] + 3-bit secondary mix class [0..7] when bit 16 == 1.
public uint faceThermal(uint2 faceZW) { return faceHasSurfaceState(faceZW) ? 0u : faceAux6(faceZW); }
public float faceSurfaceMoisture(uint2 faceZW) {
    return faceHasSurfaceState(faceZW) ? (float(faceAux6(faceZW) & 7u) / 7.0) : 0.0;
}
public uint faceSurfaceMixClass(uint2 faceZW) {
    return faceHasSurfaceState(faceZW) ? ((faceAux6(faceZW) >> 3u) & 7u) : 0u;
}

// On water sheets (levels 1..14), bits 26..31 carry local bathymetry (0 = unencoded, 1 = 0 m dry apron, 2..63 = 1..62 m).
public float faceWaterBedDepth(uint2 faceZW) {
    uint code = faceAux6(faceZW);
    return code == 0u ? -1.0 : float(code - 1u);
}
// On level-0 1/16 voxel-wave faces, bits 26..31 carry advected surface foam aeration [0..1].
public float faceWaterFoam(uint2 faceZW) {
    uint code = faceAux6(faceZW);
    return code == 0u ? 0.0 : saturate(float(code - 1u) / 62.0);
}
