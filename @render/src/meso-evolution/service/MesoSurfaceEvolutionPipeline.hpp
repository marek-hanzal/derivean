#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "meso-evolution/schema/MesoEvolutionOutputs.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>

namespace derivean::render::meso_evolution {

// Shared RAII layered GPU compute service executing the 7 physical meso-scale surface evolution operators on a
// 2048x2048 (with 512x512 multi-scale coarse acceleration) heightfield and producing baked physical masks + exact
// FP32 standing-water display surface for SiteField, Slots, Materials, and PBR consumers.
// Every operator with weight <= 0.0F is skipped cleanly on the CPU (zero compute passes recorded).
class MesoSurfaceEvolutionPipeline final {
  public:
    MesoSurfaceEvolutionPipeline() = default;
    ~MesoSurfaceEvolutionPipeline();

    MesoSurfaceEvolutionPipeline(const MesoSurfaceEvolutionPipeline&) = delete;
    MesoSurfaceEvolutionPipeline& operator=(const MesoSurfaceEvolutionPipeline&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice, std::string& errorMessageOut);
    void shutdown() noexcept;

    [[nodiscard]] bool recordEvolutionBake(SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe,
                                           SDL_GPUTexture* externalSeedElevationTexture,
                                           SDL_GPUTexture* externalSeedMasksTexture);

    [[nodiscard]] MesoEvolutionOutputs outputs() const noexcept;

  private:
    [[nodiscard]] bool copyTexture2D(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* sourceTexture,
                                     SDL_GPUTexture* destinationTexture, std::uint32_t dimension,
                                     bool cycleDestination) const noexcept;
    [[nodiscard]] bool recordTectonicAndStratigraphyPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                           const MesoEvolutionRecipe& recipe,
                                                           SDL_GPUTexture* externalSeedElevationTexture,
                                                           SDL_GPUTexture* externalSeedMasksTexture,
                                                           bool& activeElevationIsBOut, bool& activeMaterialIsBOut);
    [[nodiscard]] bool recordHydraulicAndAlluvialPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                        const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                        bool& activeMaterialIsB, bool& activeFlowIsB);
    [[nodiscard]] bool recordCoarseToFineTransportPass(SDL_GPUCommandBuffer* commandBuffer,
                                                       const MesoEvolutionRecipe& recipe, std::uint32_t operatorMode,
                                                       std::uint32_t coarseIterations, std::uint32_t fineIterations,
                                                       float operatorWeight, bool& activeElevationIsB,
                                                       bool& activeMaterialIsB, bool activeFlowIsB);
    [[nodiscard]] bool recordFineHydraulicOrThermalLoop(SDL_GPUCommandBuffer* commandBuffer,
                                                        const MesoEvolutionRecipe& recipe, std::uint32_t passMode,
                                                        std::uint32_t iterationCount,
                                                        SDL_GPUTexture* referenceElevationTexture,
                                                        bool& activeElevationIsB, bool& activeMaterialIsB,
                                                        bool& activeFlowIsB);
    [[nodiscard]] bool recordStandaloneThermalPass(SDL_GPUCommandBuffer* commandBuffer,
                                                   const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                   bool& activeMaterialIsB, bool& activeFlowIsB);
    [[nodiscard]] bool recordMaskFinalizePass(SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe,
                                              bool hasExternalSeed, bool activeElevationIsB, bool activeMaterialIsB,
                                              bool activeFlowIsB);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;

    SDL_GPUComputePipeline* tectonicStratigraphyPipeline_ = nullptr;
    SDL_GPUComputePipeline* hydraulicThermalPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceTransportPipeline_ = nullptr;
    SDL_GPUComputePipeline* maskFinalizePipeline_ = nullptr;

    // Fine 2048x2048 state and output textures.
    SDL_GPUTexture* elevationFineTextureA_ = nullptr;
    SDL_GPUTexture* elevationFineTextureB_ = nullptr;
    SDL_GPUTexture* seedElevationFineTexture_ = nullptr;
    SDL_GPUTexture* displaySurfaceElevationTexture_ = nullptr;
    SDL_GPUTexture* flowFineTextureA_ = nullptr;
    SDL_GPUTexture* flowFineTextureB_ = nullptr;
    SDL_GPUTexture* surfaceMaterialFineTextureA_ = nullptr;
    SDL_GPUTexture* surfaceMaterialFineTextureB_ = nullptr;
    SDL_GPUTexture* seedMasksFineTexture_ = nullptr;
    SDL_GPUTexture* primaryPhysicalMasksTexture_ = nullptr;
    SDL_GPUTexture* secondaryPhysicalMasksTexture_ = nullptr;
    SDL_GPUTexture* legacyMacroMasksTexture_ = nullptr;

    // Coarse 512x512 multi-scale acceleration ping-pong textures.
    SDL_GPUTexture* elevationCoarseTextureA_ = nullptr;
    SDL_GPUTexture* elevationCoarseTextureB_ = nullptr;
    SDL_GPUTexture* baseElevationCoarseTexture_ = nullptr;
    SDL_GPUTexture* flowCoarseTextureA_ = nullptr;
    SDL_GPUTexture* flowCoarseTextureB_ = nullptr;
    SDL_GPUTexture* surfaceMaterialCoarseTextureA_ = nullptr;
    SDL_GPUTexture* surfaceMaterialCoarseTextureB_ = nullptr;
    SDL_GPUTexture* seedMasksCoarseTexture_ = nullptr;
    SDL_GPUTexture* dummyStorageRgba8Texture_ = nullptr;
    SDL_GPUTexture* dummyStorageRgba16fTexture_ = nullptr;

    bool lastOutputElevationInTextureB_ = false;
};

} // namespace derivean::render::meso_evolution
