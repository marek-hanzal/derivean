module Common;

public static const float PI = 3.14159265358979323846;
public static const float TWO_PI = 6.28318530717958647692;
public static const float INV_PI = 0.31830988618379067154;

// Cancellation-free exact spherical Earth curvature drop (m) relative to a horizontal anchor `anchorXZ` (DREV-045).
// Uses sqrt(R^2 + d^2) - R = d^2 / (R + sqrt(R^2 + d^2)) scaled in km for full float32 precision out to 260+ km.
public float horizonDropFrom(float2 posXZ, float2 anchorXZ, float sphereRadius) {
    if (sphereRadius <= 1000.0) return 0.0;
    float2 dKm = (posXZ - anchorXZ) * 1e-3;
    float d2 = dot(dKm, dKm);
    float rKm = sphereRadius * 1e-3;
    return (d2 / (rKm + sqrt(rKm * rKm + d2))) * 1000.0;
}

public float horizonDrop(float3 worldPos, float3 eyePos, float sphereRadius) {
    return horizonDropFrom(worldPos.xz, eyePos.xz, sphereRadius);
}

// Fast deterministic integer hash for procedural ground variation & seams.
public float groundHash(float3 p) {
    uint3 q = asuint(int3(floor(p)));
    uint h = q.x * 374761393u + q.y * 668265263u + q.z * 2147483647u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float(h ^ (h >> 16u)) * (1.0 / 4294967296.0);
}

// Fullscreen triangle vertex position & UV [0..1] from SV_VertexID (0, 1, 2).
// Clip Y = +1 at top (uv.y = 0), Y = -1 at bottom (uv.y = 1) matching Metal / D3D12 / SDL_GPU screen UVs.
public void fullscreenTriangle(uint vid, out float4 clipPos, out float2 uv) {
    float2 pos = float2(vid == 1u ? 3.0 : -1.0, vid == 2u ? -3.0 : 1.0);
    clipPos = float4(pos, 0.0, 1.0);
    uv = float2(pos.x * 0.5 + 0.5, 0.5 - pos.y * 0.5);
}

// Exact AgX (16.5 EV) hue-preserving tone mapping (Troy Sobotka / Blender 4.x / Three.js r187).
float3 agxDefaultContrastApprox(float3 x) {
    float3 x2 = x * x;
    float3 x4 = x2 * x2;
    return 15.5 * x4 * x2 - 40.14 * x4 * x + 31.96 * x4 - 6.868 * x2 * x + 0.4298 * x2 + 0.1191 * x - 0.00232;
}

public float3 agxToneMap(float3 linearColor, float exposure) {
    const float3x3 srgbToRec2020 = float3x3(
        0.6274, 0.3293, 0.0433,
        0.0691, 0.9195, 0.0113,
        0.0164, 0.0880, 0.8956
    );
    const float3x3 rec2020ToSrgb = float3x3(
        1.6605, -0.5876, -0.0728,
        -0.1246, 1.1329, -0.0083,
        -0.0182, -0.1006, 1.1187
    );
    const float3x3 agxInset = float3x3(
        0.856627153315983, 0.0951212405381588, 0.0482516061458583,
        0.137318972929847, 0.761241990602591,  0.101439036467562,
        0.11189821299995,  0.0767994186031903, 0.811302368396859
    );
    const float3x3 agxOutset = float3x3(
        1.1271005818144368, -0.11060664309660323, -0.016493938717834573,
        -0.1413297634984383, 1.157823702216272,   -0.016493938717834257,
        -0.14132976349843826, -0.11060664309660294, 1.2519364065950405
    );
    const float minEv = -12.47393;
    const float maxEv = 4.026069;

    float3 c = max(linearColor * exposure, float3(0.0));
    c = mul(srgbToRec2020, c);
    c = mul(agxInset, c);
    c = max(c, float3(1e-10));
    c = log2(c);
    c = saturate((c - minEv) / (maxEv - minEv));
    c = agxDefaultContrastApprox(c);
    c = mul(agxOutset, c);
    c = pow(max(c, float3(0.0)), float3(2.2));
    c = mul(rec2020ToSrgb, c);
    return saturate(c);
}

public float3 linearToSrgb(float3 c) {
    float3 lo = c * 12.92;
    float3 hi = 1.055 * pow(max(c, float3(0.0)), float3(1.0 / 2.4)) - 0.055;
    return select(c <= 0.0031308, lo, hi);
}
