// Bit-exact safe-float unpacking for Word A (15-bit piecewise-linear temperature + 14-bit optical channels)
// and Word B (8-bit sqrt linear RGB albedo + 3-bit snow/ice cover).
#pragma once

float3 unpackSurfaceMatteAlbedo(float packedWord) {
    const uint bits = asuint(packedWord);
    const float3 encoded = float3(float(bits & 255u), float((bits >> 8u) & 255u), float((bits >> 16u) & 255u)) *
                           (1.0 / 255.0);
    return encoded * encoded;
}

float unpackSurfaceSnowIceCover(float packedWord) {
    return float((asuint(packedWord) >> 24u) & 7u) * (1.0 / 7.0);
}

float unpackSurfaceTemperatureKelvin(float packedWord) {
    const uint temperatureCode = asuint(packedWord) & 0x7FFFu;
    return temperatureCode < 16384u
        ? (float(temperatureCode) * 0.25)
        : (4096.0 + float(temperatureCode - 16384u));
}

// Decodes (roughness [0.08..0.98], wetness [0..1]) without unpacking unused strata/snow channels.
float2 unpackSurfaceRoughnessAndWetness(float packedTemperatureWord) {
    const uint bits = asuint(packedTemperatureWord);
    const float roughness = 0.08 + float((bits >> 15u) & 15u) * (0.90 / 15.0);
    const float wetness = float((bits >> 19u) & 15u) * (1.0 / 15.0);
    return float2(roughness, wetness);
}

// Decodes (roughness [0.08..0.98], wetness [0..1], exposedBedrockStrata [0..1], snowIceCover [0..1]).
float4 unpackSurfaceOpticalChannels(float packedTemperatureWord, float packedAlbedoWord) {
    const uint bits = asuint(packedTemperatureWord);
    const float roughness = 0.08 + float((bits >> 15u) & 15u) * (0.90 / 15.0);
    const float wetness = float((bits >> 19u) & 15u) * (1.0 / 15.0);
    const float exposedBedrockStrata = float((bits >> 23u) & 15u) * (1.0 / 15.0);
    const float snowIceCover = unpackSurfaceSnowIceCover(packedAlbedoWord);
    return float4(roughness, wetness, exposedBedrockStrata, snowIceCover);
}

// Decodes the per-vertex authoritative molten-plate flag encoded in Word A safe-float exponent bit 30 (0x40000000).
float unpackSurfaceMagmaMoltenPlateFlag(float packedTemperatureWord) {
    return (asuint(packedTemperatureWord) & 0x40000000u) != 0u ? 1.0 : 0.0;
}
