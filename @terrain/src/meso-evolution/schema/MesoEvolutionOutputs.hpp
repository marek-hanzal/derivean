#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::terrain::meso_evolution {

// Baked 2048x2048 GPU textures produced by MesoSurfaceEvolutionPipeline for SiteField, Slots, Materials, and PBR:
// - elevationMetersTexture (R32_FLOAT): authoritative solid terrain and bathymetry elevation in meters.
// - waterSurfaceElevationTexture (R32_FLOAT): smooth continuous non-kinked water surface elevation in meters (0 if
// dry).
// - primaryPhysicalMasksTexture (RGBA16F):
//     .r = bedrockExposure, .g = talusDeposit, .b = alluvialSediment, .a = waterFlowAccumulation
// - secondaryPhysicalMasksTexture (RGBA16F):
//     .r = standingWaterDepth (meters), .g = aeolianSand, .b = structuralSharpness, .a = bedrockHardness
// - tertiaryPhysicalMasksTexture (RGBA16F):
//     .r = effusiveDeposit, .g = tephraFallout, .b = dissolutionCavity, .a = massWastingAndWeathering
// - legacyMacroMasksTexture (RGBA8_UNORM):
//     .r = rockExposure, .g = structuralSharpness, .b = incisionMask, .a = slopeOrDipAttribute
struct MesoEvolutionOutputs {
    SDL_GPUTexture* elevationMetersTexture = nullptr;
    SDL_GPUTexture* waterSurfaceElevationTexture = nullptr;
    SDL_GPUTexture* primaryPhysicalMasksTexture = nullptr;
    SDL_GPUTexture* secondaryPhysicalMasksTexture = nullptr;
    SDL_GPUTexture* tertiaryPhysicalMasksTexture = nullptr;
    SDL_GPUTexture* legacyMacroMasksTexture = nullptr;
    std::uint32_t gridDimension = 2048U;

    [[nodiscard]] bool isValid() const noexcept {
        return elevationMetersTexture != nullptr && waterSurfaceElevationTexture != nullptr &&
               primaryPhysicalMasksTexture != nullptr && secondaryPhysicalMasksTexture != nullptr &&
               tertiaryPhysicalMasksTexture != nullptr && legacyMacroMasksTexture != nullptr && gridDimension > 0U;
    }
};

} // namespace derivean::terrain::meso_evolution
