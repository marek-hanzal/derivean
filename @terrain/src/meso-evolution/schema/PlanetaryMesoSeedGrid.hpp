#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"
#include "meso-evolution/schema/PlanetaryTilePhysicalSummary.hpp"

#include <cstdint>
#include <vector>

namespace derivean::terrain::meso_evolution {

// CPU-sampled 128x128 haloed planetary seed ready for GPU upload and bicubic upsampling into the 2048x2048
// MesoSurfaceEvolutionPipeline external seed textures.
struct PlanetaryMesoSeedGrid {
    PlanetaryMesoTileKey tileKey{};
    std::uint32_t gridDimension = liveMesoSeedGridDimension;
    float seedOriginEastMeters = 0.0F;
    float seedOriginSouthMeters = 0.0F;
    float seedSpacingMeters = liveMesoSeedGridSpacingMeters;
    // Signed planetary elevation + planetaryMesoElevationBiasMeters (12,000.0 m) for FP32 GPU operator stability.
    std::vector<float> biasedElevationMeters;
    // Packed RGBA8_UNORM initial material hints: (sandPotential, alluvialPotential, talusPotential, hardnessHint).
    std::vector<std::uint32_t> packedSeedMasksRgba8;
    // Packed 128x128 RGBA8_UNORM world-locked continuous operator-space weight control maps (192 KiB total):
    // A: (hydraulicWeight, talusWeight, glacialWeight, aeolianWeight)
    // B: (coastalWeight, effusiveWeight, solubleDissolutionWeight, massWastingWeight)
    // C: (exfoliationWeight, cryogenicOrMoraineWeight, piedmontFanAndTerraceWeight, structuralDipOrAnchorWeight)
    std::vector<std::uint32_t> operatorWeightsARgba8;
    std::vector<std::uint32_t> operatorWeightsBRgba8;
    std::vector<std::uint32_t> operatorWeightsCRgba8;
    PlanetaryTilePhysicalSummary summary{};
};

} // namespace derivean::terrain::meso_evolution
