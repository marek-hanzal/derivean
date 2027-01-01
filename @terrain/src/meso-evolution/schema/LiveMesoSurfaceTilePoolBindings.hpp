#pragma once

#include "meso-evolution/schema/MesoTilePoolUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::terrain::meso_evolution {

// Non-owning read-only GPU resource bundle exposed by LiveMesoSurfaceTilePool for @render consumers (Band B/C GPU
// terrain meshlets, Visibility Buffer deferred resolve, Clay/PBR shading, and Phase 3 #666 surface anchor slots).
// All texture and sampler pointers are guaranteed non-null via 1x1x4 fallbacks once initialized.
struct LiveMesoSurfaceTilePoolBindings {
    SDL_GPUTexture* elevationMetersArray = nullptr;
    SDL_GPUTexture* elevationDeltaMetersArray = nullptr;
    SDL_GPUTexture* waterSurfaceElevationArray = nullptr;
    SDL_GPUTexture* primaryPhysicalMasksArray = nullptr;
    SDL_GPUTexture* secondaryPhysicalMasksArray = nullptr;
    SDL_GPUTexture* tertiaryPhysicalMasksArray = nullptr;
    SDL_GPUSampler* linearClampSampler = nullptr;
    MesoTilePoolUniforms uniforms{};
    std::size_t allocatedGpuBytes = 0U;
    std::uint32_t cachedValidTileCount = 0U;
    std::uint32_t bakedTileCountThisFrame = 0U;
    double lastBakeMilliseconds = 0.0;
    bool active = false;
};

} // namespace derivean::terrain::meso_evolution
