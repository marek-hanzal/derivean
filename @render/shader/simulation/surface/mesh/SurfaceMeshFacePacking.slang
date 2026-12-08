#pragma once

uint packFaceMaterialOcclusion(uint materialIndex, uint faceSlot, float ambientOcclusion) {
    const uint aoByte = uint(clamp(round(ambientOcclusion * 255.0), 0.0, 255.0));
    return (materialIndex << 11u) | ((faceSlot & 7u) << 8u) | aoByte;
}

uint packNormalXZ16(float3 n) {
    const uint bx = uint(clamp(round((n.x * 0.5 + 0.5) * 255.0), 0.0, 255.0));
    const uint bz = uint(clamp(round((n.z * 0.5 + 0.5) * 255.0), 0.0, 255.0));
    return bx | (bz << 8u);
}

uint packTwoNormals32(float3 n0, float3 n1) {
    return packNormalXZ16(n0) | (packNormalXZ16(n1) << 16u);
}
