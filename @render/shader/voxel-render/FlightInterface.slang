// SDL3 guarantees R32_FLOAT for both SAMPLER and COLOR_TARGET. Pack two
// 14-bit source ordinals into finite normal binary32 magnitudes in the
// inclusive bit range 0x38000000..0x47ffffff. Neither signed zero is valid.
float encodeFlightSource(uint sources, bool entering) {
    const float magnitude = asfloat(0x38000000u + sources);
    return entering ? magnitude : -magnitude;
}

uint2 decodeFlightSource(float value) {
    const uint sources = asuint(abs(value)) - 0x38000000u;
    return uint2(sources & 0x3fffu, sources >> 14);
}
