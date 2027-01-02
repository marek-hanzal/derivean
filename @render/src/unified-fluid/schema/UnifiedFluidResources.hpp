#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::unifiedFluid {

// Owns all fixed-size simulation textures/buffers (Layer A, Layer B, #724 wavelets) and lazily-allocated
// backing-resolution Layer C screen-space narrow-range surface textures.
struct UnifiedFluidResources {
    // Layer A: 3-ring packed 768x256 2D shallow-water pipe-model clipmap (ping-pong double buffered).
    SDL_GPUTexture* shallowWaterStateTextureA = nullptr;
    SDL_GPUTexture* shallowWaterStateTextureB = nullptr;
    SDL_GPUTexture* shallowWaterBedAndTurbidityTexture = nullptr;
    SDL_GPUTexture* shallowWaterRheologyTexture = nullptr;
    SDL_GPUTexture* shallowWaterFluxTexture = nullptr;
    SDL_GPUTexture* shallowWaterFlowPatchTextureA = nullptr;
    SDL_GPUTexture* shallowWaterFlowPatchTextureB = nullptr;
    // Fixed-point int32 per-cell Ring 0 atomic depth delta for conservative 2D <-> 3D mass transfer (256x256 x 4B).
    SDL_GPUBuffer* shallowWaterMassExchangeBuffer = nullptr;

    // #724 Shoreline Water Surface Wavelets (Jeschke & Wojtan 2018/2020) over live Meso bathymetry.
    SDL_GPUTexture* waveletSpectrumBins03TextureA = nullptr;
    SDL_GPUTexture* waveletSpectrumBins03TextureB = nullptr;
    SDL_GPUTexture* waveletSpectrumBins47TextureA = nullptr;
    SDL_GPUTexture* waveletSpectrumBins47TextureB = nullptr;
    SDL_GPUTexture* waveletBathymetryTexture = nullptr;
    SDL_GPUTexture* waveletResolvedFieldTexture = nullptr;

    // Layer B: Local 3D PBF/MLS-MPM particle pool (131,072 particles) + 64x32x64 fixed-point Eulerian grid.
    SDL_GPUBuffer* particlePoolBuffer = nullptr;
    SDL_GPUBuffer* activeParticleIndicesBuffer = nullptr;
    SDL_GPUBuffer* particleGridFixedPointBuffer = nullptr;
    SDL_GPUBuffer* particleGridVelocityVorticityBuffer = nullptr;
    SDL_GPUBuffer* simulationCountersAndIndirectDrawBuffer = nullptr;

    // Layer C: Backing-resolution Narrow-Range Bilateral Depth Filter textures (allocated lazily only when 3D
    // particles are active so calm scenes use 0 extra screen-space VRAM and stay DRS-reallocation-free).
    SDL_GPUTexture* narrowRangeRawLinearDepthTexture = nullptr;
    SDL_GPUTexture* narrowRangeHorizontalDepthTexture = nullptr;
    SDL_GPUTexture* narrowRangeFilteredDepthTexture = nullptr;
    SDL_GPUTexture* narrowRangeParticleMaterialTexture = nullptr;
    SDL_GPUTexture* narrowRangeParticleThicknessTexture = nullptr;
    SDL_GPUTexture* narrowRangeDepthStencilTexture = nullptr;
    std::uint32_t narrowRangeBackingWidthPixels = 0U;
    std::uint32_t narrowRangeBackingHeightPixels = 0U;

    // 1x1 zeroed fallbacks so bindings are always valid even when simulation is disabled or uninitialized.
    SDL_GPUTexture* fallbackFloatFourTexture2d = nullptr;
    SDL_GPUTexture* fallbackHalfFourTexture2d = nullptr;
    SDL_GPUTexture* fallbackHalfSingleTexture2d = nullptr;
    SDL_GPUTexture* fallbackThreeDimensionalTexture = nullptr;
    SDL_GPUTexture* fallbackThreeDimensionalUintTexture = nullptr;
    SDL_GPUTexture* fallbackTwoDimensionalArrayTexture = nullptr;

    std::size_t allocatedSimulationGpuBytes = 0U;
    std::size_t allocatedNarrowRangeGpuBytes = 0U;

    [[nodiscard]] std::size_t totalAllocatedGpuBytes() const noexcept {
        return allocatedSimulationGpuBytes + allocatedNarrowRangeGpuBytes;
    }

    [[nodiscard]] bool hasSimulationResourcesComplete() const noexcept {
        return shallowWaterStateTextureA != nullptr && shallowWaterStateTextureB != nullptr &&
               shallowWaterBedAndTurbidityTexture != nullptr && shallowWaterRheologyTexture != nullptr &&
               shallowWaterFluxTexture != nullptr && shallowWaterFlowPatchTextureA != nullptr &&
               shallowWaterFlowPatchTextureB != nullptr && shallowWaterMassExchangeBuffer != nullptr &&
               waveletSpectrumBins03TextureA != nullptr && waveletSpectrumBins03TextureB != nullptr &&
               waveletSpectrumBins47TextureA != nullptr && waveletSpectrumBins47TextureB != nullptr &&
               waveletBathymetryTexture != nullptr && waveletResolvedFieldTexture != nullptr &&
               particlePoolBuffer != nullptr && activeParticleIndicesBuffer != nullptr &&
               particleGridFixedPointBuffer != nullptr && particleGridVelocityVorticityBuffer != nullptr &&
               simulationCountersAndIndirectDrawBuffer != nullptr && fallbackFloatFourTexture2d != nullptr &&
               fallbackHalfFourTexture2d != nullptr && fallbackHalfSingleTexture2d != nullptr &&
               fallbackThreeDimensionalTexture != nullptr && fallbackThreeDimensionalUintTexture != nullptr &&
               fallbackTwoDimensionalArrayTexture != nullptr;
    }

    [[nodiscard]] bool hasNarrowRangeResourcesComplete(std::uint32_t widthPixels,
                                                       std::uint32_t heightPixels) const noexcept {
        return narrowRangeRawLinearDepthTexture != nullptr && narrowRangeHorizontalDepthTexture != nullptr &&
               narrowRangeFilteredDepthTexture != nullptr && narrowRangeParticleMaterialTexture != nullptr &&
               narrowRangeParticleThicknessTexture != nullptr && narrowRangeDepthStencilTexture != nullptr &&
               narrowRangeBackingWidthPixels == widthPixels && narrowRangeBackingHeightPixels == heightPixels;
    }
};

} // namespace derivean::render::unifiedFluid
