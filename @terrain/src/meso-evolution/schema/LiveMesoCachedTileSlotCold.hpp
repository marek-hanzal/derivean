#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/PlanetaryTilePhysicalSummary.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::terrain::meso_evolution {

// Cold per-tile payload for LiveMesoSurfaceTilePool stored strictly out-of-line from LiveMesoCachedTileSlotHot:
// holds compiled bake recipes, physical summaries, GPU readback buffers, 64 KiB Morton-tiled 64x64 envelopes, and
// CPU-only 128x128 operator-space weight maps for honest per-cell [I] surface inspection (0 bytes GPU VRAM).
struct LiveMesoCachedTileSlotCold {
    MesoEvolutionRecipe compiledRecipe{};
    PlanetaryTilePhysicalSummary physicalSummary{};
    SDL_GPUBuffer* readbackGpuBuffer = nullptr;
    // Per 64x64 cell conservative envelope stored in hybrid 8x8 Morton-tiled layout (8x8 macro-tiles in 2D Morton
    // order, stride-1 linear intra-tile rows) for L1/L2 locality across 2x2 bilinear queries and rectangular brick
    // envelope scans: x = minimumDeltaMeters, y = centerDeltaMeters, z = maximumDeltaMeters,
    // w = centerSignedElevationMeters.
    std::array<glm::vec4, liveMesoReadbackDimension * liveMesoReadbackDimension> cpuElevationEnvelope64x64{};
    bool hasOperatorWeightMaps = false;
    std::vector<std::uint32_t> operatorWeightsARgba8;
    std::vector<std::uint32_t> operatorWeightsBRgba8;
    std::vector<std::uint32_t> operatorWeightsCRgba8;
};

} // namespace derivean::terrain::meso_evolution
