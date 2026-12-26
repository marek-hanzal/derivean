// Bit-exact safe-float unpacking for Word A (15-bit piecewise-linear temperature + 14-bit optical channels)
// and Word B (8-bit sqrt linear RGB albedo + 3-bit snow/ice cover + 2-bit liquid water fraction).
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

float unpackSurfaceLiquidWaterFraction(float packedWord) {
    return float((asuint(packedWord) >> 27u) & 3u) * (1.0 / 3.0);
}

float unpackSurfaceTemperatureKelvin(float packedWord) {
    const uint temperatureCode = asuint(packedWord) & 0x7FFFu;
    return temperatureCode < 16384u
        ? (float(temperatureCode) * 0.25)
        : (4096.0 + float(temperatureCode - 16384u));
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

float unpackSurfaceMineralGrainScale(float packedTemperatureWord) {
    return float((asuint(packedTemperatureWord) >> 27u) & 3u) * (1.0 / 3.0);
}

// Decodes the per-vertex authoritative molten-plate flag encoded in Word A safe-float exponent bit 30 (0x40000000).
float unpackSurfaceMagmaMoltenPlateFlag(float packedTemperatureWord) {
    return (asuint(packedTemperatureWord) & 0x40000000u) != 0u ? 1.0 : 0.0;
}

// Decodes a chunk-corner safe-float layer cover word (bit 31 = 0, bit 30 = 1, bit 29 = 0) into
// (soil, vegetation, talusScree, glacialBlueIce) in [0..1].
float4 unpackSurfaceChunkCornerLayerCover(float packedWord) {
    const uint bits = asuint(packedWord);
    if ((bits & 0xE0000000u) != 0x40000000u) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float inverseSevenBit = 1.0 / 127.0;
    return float4(
        float(bits & 127u) * inverseSevenBit,
        float((bits >> 7u) & 127u) * inverseSevenBit,
        float((bits >> 14u) & 127u) * inverseSevenBit,
        float((bits >> 21u) & 127u) * inverseSevenBit);
}

// Decodes heightfield chunk layer regimes from primaryAlbedos[290]; returns false for synthetic/default zero words.
bool unpackSurfaceChunkLayerRegimes(float packedWord, out uint lithologyFamilyOut, out uint soilRegimeOut,
                                    out uint vegetationRegimeOut) {
    const uint bits = asuint(packedWord);
    if ((bits & 0xE0000000u) != 0x40000000u || ((bits >> 9u) & 1u) == 0u) {
        lithologyFamilyOut = 0u;
        soilRegimeOut = 0u;
        vegetationRegimeOut = 0u;
        return false;
    }
    lithologyFamilyOut = min(bits & 7u, 5u);
    soilRegimeOut = min((bits >> 3u) & 7u, 6u);
    vegetationRegimeOut = min((bits >> 6u) & 7u, 5u);
    return true;
}

// Decodes rock-formation/chunk geologicalStructure.zw bits [24..28] into chunkLayerRegimesAndIce.
float4 unpackGeologicalLayerRegimesAndIce(float4 packedGeologicalStructure) {
    const uint fabricBits = asuint(packedGeologicalStructure.z);
    const uint coherenceDipBits = asuint(packedGeologicalStructure.w);
    if ((fabricBits & 0x20000000u) == 0u || (coherenceDipBits & 0x20000000u) == 0u) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const uint dominantLithologyFamily = min((fabricBits >> 24u) & 7u, 5u);
    const float glacialBlueIceShare = float((fabricBits >> 27u) & 3u) * (1.0 / 3.0);
    const uint soilRegime = min((coherenceDipBits >> 24u) & 7u, 6u);
    const bool layeredSurfaceEnabled = ((coherenceDipBits >> 27u) & 1u) != 0u;
    return float4(float(dominantLithologyFamily), float(soilRegime), 0.0,
                  layeredSurfaceEnabled ? (1.0 + saturate(glacialBlueIceShare)) : 0.0);
}

// Decodes heightfield chunk melt-crust corner bulk temperatures from primaryAlbedos[291] (albedoTailWord.w).
void unpackSurfaceChunkMagmaCrustHeader(float packedWord, out float4 cornerBulkTemperaturesKelvinOut,
                                        out bool headerValidOut) {
    const uint bits = asuint(packedWord);
    if ((bits & 0xE0000000u) != 0x40000000u) {
        cornerBulkTemperaturesKelvinOut = float4(0.0, 0.0, 0.0, 0.0);
        headerValidOut = false;
        return;
    }
    const float baseBulkKelvin = float(bits & 0x0FFFu) * 2.0;
    const float cornerStepKelvin = ((bits >> 28u) & 1u) != 0u ? 16.0 : 2.0;
    cornerBulkTemperaturesKelvinOut = float4(
        baseBulkKelvin + float((bits >> 12u) & 15u) * cornerStepKelvin,
        baseBulkKelvin + float((bits >> 16u) & 15u) * cornerStepKelvin,
        baseBulkKelvin + float((bits >> 20u) & 15u) * cornerStepKelvin,
        baseBulkKelvin + float((bits >> 24u) & 15u) * cornerStepKelvin);
    headerValidOut = true;
}
