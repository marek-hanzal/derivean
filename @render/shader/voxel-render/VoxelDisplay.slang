float4 encodeVoxelDisplay(float3 linear) {
    // IEC 61966-2-1. The target is plain UNORM.
    return float4(select(linear <= 0.0031308, 12.92 * linear, 1.055 * pow(linear, 1.0 / 2.4) - 0.055), 1);
}
